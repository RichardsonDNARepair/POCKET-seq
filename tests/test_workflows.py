import csv
import gzip
import io
import math
import random
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import guide_scan
from energy import HeightModel
from pocketseq import main

GUIDE = "GGCTGCGTGCGGGGCCGAAG"
RC = str.maketrans("ACGT", "TGCA")


def read_rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Workflows(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.tss = self.root / "tss.tsv"
        self.tss.write_text("chrom\tTSS0\tstrand\tgene_id\tgene_name\n"
                            "scaffold\t1100\t+\tid1\tGene1\nscaffold\t1101\t-\tid2\tGene2\n")
        self.terms = self.root / "terms.tsv"
        self.terms.write_text("gene_id\tterm_id\tterm_name\nid1\tPW1\tExample pathway\n")

    def run_cmd(self, mode, out, *args):
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            main([mode, "--assembly", "custom", "--tss", str(self.tss), "--out", str(self.root/out), *map(str, args)])

    def test_invalid_spacers_stop_before_scan_and_identify_input(self):
        guides = self.root / "guides.tsv"
        out = self.root / "results"
        top5 = "\t".join(["library_guide", "", "Top5", "", "GENE", "", "", "", GUIDE[1:], ""])
        header = "guide\tguide_sequence\n"
        cases = [
            (GUIDE + "\n" + GUIDE[:18], "guide_2", "18 nt. Expected 19 or 20 nt"),
            (header + "long\t" + GUIDE + "A", "long", "21 nt. Expected 19 or 20 nt"),
            (header + "with_pam\t" + GUIDE + "TGG", "with_pam", "23 nt. Expected 19 or 20 nt"),
            (header + "empty\t", "empty", "0 nt. Expected 19 or 20 nt"),
            (header + "ambiguous\tN" + GUIDE[1:], "ambiguous", "invalid spacer character(s) 'N'"),
            (top5, "Top5 row 1 (library_guide)", "19 nt. Expected 20 nt"),
        ]
        for content, guide, message in cases:
            with self.subTest(guide=guide):
                guides.write_text(content + "\n")
                stderr = io.StringIO()
                with redirect_stderr(stderr), self.assertRaises(SystemExit) as error:
                    main(["guides", "--assembly", "custom", "--tss", str(self.tss),
                          "--guides", str(guides), "--fasta", str(self.root / "unused.fa"), "--out", str(out)])
                self.assertEqual(error.exception.code, 2)
                self.assertIn(guide, stderr.getvalue())
                self.assertIn(message, stderr.getvalue())
                self.assertFalse(out.exists())

    def test_both_strands_boundaries_and_counts(self):
        rng = random.Random(28)
        ref = list("".join(rng.choices("ACGT", k=2600)))
        one = list(GUIDE)
        one[-4] = "C"
        self.assertNotEqual(one[-4], GUIDE[-4])
        bad = one.copy()
        bad[-9] = "A" if GUIDE[-9] != "A" else "T"
        inserts = [(0, GUIDE+"CGG"), (85, GUIDE+"AGG"), (190, ("".join(one)+"TGG").translate(RC)[::-1]),
                   (360, "".join(bad)+"TGG"), (1100, GUIDE+"TGG"), (1500, "N"+GUIDE[1:]+"AGG"),
                   (2577, (GUIDE+"AGG").translate(RC)[::-1])]
        for pos, seq in inserts:
            ref[pos:pos+23] = seq
        ref = "".join(ref)
        fa = self.root / "ref.fa"
        fa.write_text(">scaffold\n"+ref+"\n")
        pysam.faidx(str(fa))
        inp = self.root / "guides.tsv"
        inp.write_text("guide\tguide_sequence\tbatch\ttarget_chrom\ttarget_start0\ttarget_end0\n"
                       f"g\t{GUIDE}\tA\tscaffold\t85\t108\n"
                       f"copy\t{GUIDE.lower().replace('t','u')}\tB\t\t\t\nshort\t{GUIDE[1:]}\tB\t\t\t\n"
                       "zero\tAAAAAAAAAAAAAAAAAAAA\tB\t\t\t\n")
        with patch.object(guide_scan, "BLOCK", 43):
            self.run_cmd("guides", "result", "--fasta", fa, "--guides", inp, "--emit-sites", "all")
        summary = {r["guide"]: r for r in read_rows(self.root/"result/guide_summary.tsv")}
        sites = { (int(r["start0"]),r["strand"]): r for r in read_rows(self.root/"result/sites.tsv.gz") if r["guide"]=="g" }
        gold = {}
        for start in range(len(ref)-22):
            forward = ref[start:start+23]
            for st, site in [("+",forward),("-",forward.translate(RC)[::-1])]:
                if set(site)-set("ACGT") or not site.endswith("GG"):
                    continue
                mm = sum(a != b for a,b in zip(site[12:20], GUIDE[-8:]))
                if mm==0 or (mm==1 and site[8:12] == GUIDE[-12:-8]):
                    gold[start,st] = site
        self.assertEqual(set(gold), set(sites))
        self.assertIn((190,"-"), gold)
        self.assertNotIn((360,"+"), gold)
        self.assertEqual(len(sites), len([r for r in read_rows(self.root/"result/sites.tsv.gz") if r["guide"]=="g"]))
        promoter, genome = [], []
        for (start,st), seq in gold.items():
            row = sites[start,st]
            self.assertEqual(row["sequence_5to3"], seq)
            flank = ref[max(0,start-250):start]+ref[start+23:start+273]
            ngc=(flank.count("G")+flank.count("C"))/sum(flank.count(b) for b in "ACGT")
            self.assertAlmostEqual(float(row["GC250"]),ngc)
            after = (ref[start+23:start+24] if st=="+" else ref[max(0,start-1):start].translate(RC)) or "N"
            self.assertEqual(row["post_PAM_base"],after)
            mid = start+(15.5 if st=="+" else 6.5)
            near = [f"id{i+1}" for i,p in enumerate([1100,1101]) if abs(mid-p)<=1000]
            self.assertEqual(row["promoter_gene_ids"],";".join(near))
            if (start,st)!=(85,"+"):
                genome.append(float(row["eta"]))
                if near:promoter.append(float(row["eta"]))
        for label, vals in [("genome",genome),("promoter",promoter)]:
            self.assertEqual(int(summary["g"][label+"_sites"]),len(vals))
            self.assertAlmostEqual(float(summary["g"][label+"_sum_eta"]),sum(vals))
            self.assertAlmostEqual(float(summary["g"][label+"_mean_eta"]),sum(vals)/len(vals))
        self.assertEqual(summary["g"]["batch"],"A")
        self.assertEqual(summary["copy"]["guide_sequence"], GUIDE.lower().replace("t", "u"))
        self.assertEqual(int(summary["copy"]["genome_sites"]), len(genome)+1)
        self.assertEqual(summary["copy"]["genome_sum_eta"],summary["short"]["genome_sum_eta"])
        self.assertEqual(summary["zero"]["genome_sites"],"0")
        self.assertEqual(summary["zero"]["multiple_perfect_matches"], "0")
        self.assertEqual(summary["zero"]["genome_mean_eta"],"NA")
        self.assertEqual(summary["zero"]["genome_sum_eta"],"0.0")
        reference_model = HeightModel()
        self.assertEqual(reference_model.e12(GUIDE,GUIDE+"CGG"),9.51)
        self.assertAlmostEqual(reference_model.eta(9.51,.752,"C"),5.7009811201)

    def test_rank_full_matches_by_supplied_length_and_target_coordinates(self):
        exact = GUIDE + "TGG"
        distal = "A" + GUIDE[1:] + "TGG"
        partial = "AA" + GUIDE[2:] + "TGG"
        sites = [exact, exact.translate(RC)[::-1], distal] + [partial] * 37 + [exact]
        fasta = self.root / "perfect.fa"
        fasta.write_text(">scaffold\n" + "".join("T"*300 + site + "T"*300 for site in sites) + "\n")
        pysam.faidx(str(fasta))
        guides = self.root / "guides.tsv"
        guides.write_text("guide\tguide_sequence\ttarget_chrom\ttarget_start0\ttarget_end0"
                          "\ttarget_peak_start0\ttarget_peak_end0\n"
                          f"known20\t{GUIDE}\tscaffold\t300\t323\t\t\n"
                          f"known19\t{GUIDE[1:]}\tscaffold\t300\t323\t\t\n"
                          f"unknown20\t{GUIDE}\t\t\t\t\t\n"
                          f"unknown19\t{GUIDE[1:]}\t\t\t\t\t\n"
                          f"masked\t{GUIDE}\tscaffold\t300\t323\t300\t946\n")
        self.run_cmd("guides", "matches", "--guides", guides, "--fasta", fasta, "--emit-sites", "all")
        out = self.root / "matches"
        summaries = read_rows(out / "guide_summary.tsv")
        shortlist = read_rows(out / "shortlist.tsv.gz")
        details = {(r["guide"], r["start0"], r["strand"]): r for r in read_rows(out / "sites.tsv.gz")}
        # All sites tie on eta. Coordinates distinguish eligible sites at the cutoff.
        expected_ranks = {
            "known20": (40, ["923", "1546"]), "known19": (40, ["923", "1546"]),
            "unknown20": (41, ["300", "923"]), "unknown19": (41, ["300", "923"]),
            "masked": (39, ["1546", "2169"]),
        }
        for row in summaries:
            guide = row["guide"]
            known = row["target_status"] == "specified"
            count, starts = expected_ranks[guide]
            self.assertEqual(int(row["genome_perfect_matches"]), 4 if guide.endswith("19") else 3)
            self.assertEqual(row["multiple_perfect_matches"], "1")
            self.assertEqual(int(row["rank_eligible_sites"]), count)
            self.assertEqual(row["shortlist_sites"], "2")
            selected = [r for r in shortlist if r["guide"] == guide]
            self.assertEqual([r["start0"] for r in selected], starts)
            for hit in selected:
                detail = details[guide, hit["start0"], hit["strand"]]
                self.assertEqual(hit["full_spacer_match"], detail["full_spacer_match"])
                self.assertEqual(hit["target_status"], "off_target" if known else "unknown")
                self.assertEqual(hit["target_status"], detail["target_status"])
            self.assertEqual(details[guide, "300", "+"]["target_status"], "intended" if known else "unknown")
            self.assertEqual(details[guide, "923", "-"]["full_spacer_match"], "1")
            self.assertEqual(details[guide, "1546", "+"]["full_spacer_match"], "1" if guide.endswith("19") else "0")
            self.assertEqual(details[guide, str(300 + 623*40), "+"]["full_spacer_match"], "1")

    def test_replication_targets_go_and_units(self):
        def narrow(a,b,name,fe,summit,q=4):
            return f"scaffold\t{a}\t{b}\t{name}\t100\t.\t{fe}\t6\t{q}\t{summit-a}\n"
        p1=self.root/"a.narrowPeak.gz"
        with gzip.open(p1,"wt") as f:
            f.write(narrow(90,120,"a",9,100)+narrow(495,505,"b",20,500)+narrow(800,810,"x",15,805)+narrow(1300,1310,"q",20,1305,.8))
        p2=self.root/"b_peaks.xls"
        p2.write_text("# MACS3\nchr\tstart\tend\tabs_summit\tfold_enrichment\t-log10(qvalue)\tname\n"
                      "scaffold\t101\t125\t111\t4\t4\tc\n"
                      "scaffold\t497\t507\t501\t3\t4\td\n"
                      "scaffold\t811\t820\t816\t15\t4\ty\n"
                      "scaffold\t1301\t1310\t1306\t20\t4\tz\n")
        pooled=self.root/"pooled.narrowPeak"
        pooled.write_text(narrow(803,815,"bridge",50,812))
        inputs=("--guide","g","--replicates",p1,p2,"--pooled",pooled,"--pathways",self.terms)
        args=(*inputs,"--target","scaffold","490","513")
        self.run_cmd("peaks","fe",*args)
        rows=read_rows(self.root/"fe/promoter_peaks.tsv")
        self.assertEqual(len(rows),1)
        self.assertEqual((rows[0]["summit0"],rows[0]["signed_distance_bp"]),("100","-1000"))
        self.assertAlmostEqual(float(rows[0]["signal_geomean"]),6)
        self.assertEqual(rows[0]["term_names"],"Example pathway")
        self.assertEqual(len(read_rows(self.root/"fe/intended_promoters.tsv")),2)
        seed_fields = {"shortlisted_seed_count", "best_branch_rank", "best_eta"}
        for table in ("replicated_peaks", "promoter_peaks", "intended_promoters"):
            first = read_rows(self.root / "fe" / (table + ".tsv"))[0]
            self.assertTrue((seed_fields | {"strong_off_target"}).isdisjoint(first))
        bed1=self.root/"fr1.bed";bed2=self.root/"fr2.bed"
        bed1.write_text("scaffold\t349\t350\nscaffold\t350\t351\nscaffold\t351\t352\n")
        bed2.write_text("scaffold\t0\t1\n")
        self.run_cmd("peaks","counts",*args,"--fragments",bed1,bed2,"--effective-sizes","1000000","1000000")
        row=read_rows(self.root/"counts/promoter_peaks.tsv")[0]
        self.assertEqual((row["rep1_fragments"],row["rep2_fragments"],row["signal_unit"]),("2","1","nCPM"))
        self.assertAlmostEqual(float(row["signal_geomean"]),math.sqrt(2))
        self.assertEqual(row["strong_off_target"], "1")
        self.assertTrue(seed_fields.isdisjoint(row))

        seeds = self.root / "shortlist.tsv"
        seeds.write_text("guide\tchrom\tseed_start0\tseed_end0\tseed_mid0\tbranch_rank\teta\n"
                         "g\tscaffold\t100\t111\t104.5\t7\t2.5\n")
        self.run_cmd("peaks", "linked", *inputs, "--shortlist", seeds, "--fragments", bed1, bed2,
                     "--effective-sizes", "1000000", "1000000")
        linked = read_rows(self.root / "linked/promoter_peaks.tsv")
        self.assertTrue(all("strong_off_target" not in r for r in linked))
        self.assertEqual({(r["shortlisted_seed_count"], r["best_branch_rank"], r["best_eta"]) for r in linked},
                         {("1", "7", "2.5"), ("0", "NA", "NA")})
        with self.assertRaises(SystemExit):self.run_cmd("peaks","invalid","--guide","g","--replicates",p1,p1,"--pathways",self.terms)
        self.assertFalse((self.root/"invalid").exists())

    def test_guide_go_terms_follow_promoter_order_in_both_outputs(self):
        with self.tss.open("a") as stream:
            stream.write("scaffold\t1102\t+\tid3\tGene3\nscaffold\t1103\t+\tid1\tGene1\n")
        self.terms.write_text("gene_id\tgene_name\tterm_id\tterm_name\n"
                              "\tGene1\tGO:2\tSecond term\nid1\t\tGO:1\tFirst term\n"
                              "\tGene1\tGO:1\tFirst term\nid3\t\tGO:3\tThird; term | example\n")
        fasta = self.root / "genes.fa"
        site = "A" + GUIDE[1:] + "CGG"
        fasta.write_text(">scaffold\n" + "N"*500 + (site+"N"*10)*40 + "N"*1200 + site + "\n")
        pysam.faidx(str(fasta))
        guides = self.root / "guides.txt"
        guides.write_text(GUIDE + "\n")
        args = ("--fasta", fasta, "--guides", guides)
        self.run_cmd("guides", "baseline", *args)
        self.run_cmd("guides", "annotated", *args, "--pathways", self.terms)
        self.run_cmd("guides", "all", *args, "--pathways", self.terms, "--emit-sites", "all")
        self.run_cmd("guides", "short", *args, "--pathways", self.terms, "--emit-sites", "shortlist")
        expected_ids = "GO:1;GO:2 |  | GO:3"
        expected_names = r"First term;Second term |  | Third\; term \| example"
        for name in ["sites.tsv.gz", "shortlist.tsv.gz"]:
            baseline = read_rows(self.root/"baseline"/name)
            rows = read_rows(self.root/"annotated"/name)
            self.assertTrue(rows)
            self.assertEqual(len(baseline), len(rows))
            for old, new in zip(baseline, rows):
                self.assertEqual((old.pop("term_ids"), old.pop("term_names")), ("", ""))
                annotated = bool(new["promoter_gene_ids"])
                if annotated:
                    self.assertEqual(new["promoter_gene_ids"], "id1;id2;id3")
                self.assertEqual((new.pop("term_ids"), new.pop("term_names")),
                                 (expected_ids, expected_names) if annotated else ("", ""))
                self.assertEqual(old, new)
        all_rows = read_rows(self.root/"all/sites.tsv.gz")
        self.assertTrue(any(not row["promoter_gene_names"] for row in all_rows))
        for row in all_rows:
            if not row["promoter_gene_names"]:
                self.assertEqual((row["term_ids"], row["term_names"]), ("", ""))
        shortlist = read_rows(self.root/"short/shortlist.tsv.gz")
        self.assertTrue(any(row["term_ids"] == expected_ids for row in shortlist))
        self.assertEqual(shortlist, read_rows(self.root/"annotated/shortlist.tsv.gz"))

    def test_three_replicates_need_one_shared_base(self):
        paths = [self.root / f"r{i}.narrowPeak" for i in range(3)]
        for i, ((a, b), path) in enumerate(zip([(100, 120), (110, 130), (120, 140)], paths)):
            path.write_text(f"scaffold\t{a}\t{b}\tchain{i}\t100\t.\t9\t6\t4\t5\n"
                            f"scaffold\t500\t520\tcore{i}\t100\t.\t8\t6\t4\t5\n")
        pooled = self.root / "pooled.narrowPeak"
        pooled.write_text("scaffold\t519\t560\tbridge\t100\t.\t2\t6\t4\t2\n"
                          "scaffold\t550\t570\tsatellite\t100\t.\t100\t6\t4\t16\n")
        self.run_cmd("peaks", "triple", "--guide", "g", "--replicates", *paths, "--pooled", pooled,
                     "--pathways", self.terms)
        rows = read_rows(self.root / "triple/promoter_peaks.tsv")
        self.assertEqual({r["summit0"] for r in rows}, {"505"})
        self.assertEqual({r["core_start0"] for r in rows}, {"500"})
        self.assertEqual({r["locus_id"] for r in rows}, {"g|scaffold:500-570"})

    def test_shortlist_exclusions_rounding_and_promoter_order(self):
        variant = "A" + GUIDE[1:] + "AGG"
        exact = GUIDE + "AGG"
        sequence = list("T" * 30000)
        sequence[100:123] = exact
        sequence[150:173] = variant
        sequence[220:243] = exact
        for i in range(30):
            start = 1000 + 900*i
            sequence[start:start+23] = variant
        fasta = self.root / "rank.fa"
        fasta.write_text(">scaffold\n" + "".join(sequence) + "\n")
        pysam.faidx(str(fasta))
        # Only the last candidate is promoter-proximal.
        self.tss.write_text("chrom\tTSS0\tstrand\tgene_id\tgene_name\nscaffold\t27116\t+\tid\tG\n")
        guides = self.root / "rank.tsv"
        guides.write_text("guide\tguide_sequence\ttarget_chrom\ttarget_start0\ttarget_end0"
                          "\ttarget_peak_start0\ttarget_peak_end0\n"
                          f"g\t{GUIDE}\tscaffold\t100\t123\t90\t173\n")
        self.run_cmd("guides", "ranked", "--guides", guides, "--fasta", fasta, "--window", 1)
        summary = read_rows(self.root / "ranked/guide_summary.tsv")[0]
        self.assertEqual((summary["genome_perfect_matches"], summary["genome_sites"]), ("2", "32"))
        self.assertEqual((summary["rank_eligible_sites"], summary["shortlist_sites"],
                          summary["shortlist_promoter_sites"]), ("31", "2", "0"))
        ranks = read_rows(self.root / "ranked/shortlist.tsv.gz")
        self.assertEqual([(r["branch_rank"], r["start0"]) for r in ranks], [("1", "220"), ("2", "1000")])
        self.assertEqual((ranks[0]["seed_start0"], ranks[0]["seed_end0"]), ("232", "243"))
        self.assertAlmostEqual(float(ranks[0]["predicted_nCPM"]), 2**float(ranks[0]["eta"]))
        self.assertEqual(len(read_rows(self.root / "ranked/sites.tsv.gz")), 1)

        self.run_cmd("guides", "summary", "--guides", guides, "--fasta", fasta, "--emit-sites", "none")
        self.assertEqual(read_rows(self.root / "summary/guide_summary.tsv")[0]["rank_eligible_sites"], "NA")
        self.assertFalse((self.root / "summary/shortlist.tsv.gz").exists())

    def test_plain_19nt_spacer_and_half_even_budget(self):
        site = GUIDE + "AGG"
        contigs = ["z", "a"]
        fasta = self.root / "plain.fa"
        with fasta.open("w") as f:
            for chrom in contigs:
                f.write(f">{chrom}\n" + ("T"*300 + site + "T"*300)*25 + "\n")
        pysam.faidx(str(fasta))
        guides = self.root / "plain.txt"
        guides.write_text(GUIDE[1:].lower().replace("t", "u") + "\n" + GUIDE + "\n")
        self.tss.write_text("chrom\tTSS0\tstrand\tgene_id\tgene_name\nz\t315\t+\tid1\tG\n")
        self.run_cmd("guides", "plain", "--fasta", fasta, "--guides", guides, "--emit-sites", "shortlist")
        short, full = read_rows(self.root / "plain/guide_summary.tsv")
        self.assertEqual((short["guide"], short["rank_eligible_sites"], short["shortlist_sites"]),
                         ("guide_1", "50", "2"))
        self.assertEqual((full["genome_perfect_matches"], full["shortlist_sites"]), ("50", "2"))
        sites = read_rows(self.root / "plain/shortlist.tsv.gz")
        self.assertEqual([r["chrom"] for r in sites], ["z"] * 4)

    def test_shortlist_overlap_and_strong_peak(self):
        reps = [self.root / f"rep{i}.narrowPeak" for i in (1, 2)]
        for i, path in enumerate(reps):
            path.write_text(f"scaffold\t100\t200\tcore{i}\t0\t.\t4\t6\t4\t20\n")
        pooled = self.root / "pool.narrowPeak"
        pooled.write_text("scaffold\t100\t200\tpool\t0\t.\t8\t6\t4\t40\n")
        common = ["--guide", "g", "--replicates", *reps, "--pooled", pooled, "--pathways", self.terms]
        self.tss.write_text("chrom\tTSS0\tstrand\tgene_id\tgene_name\nscaffold\t123\t+\tid1\tGene1\n")
        seeds = self.root / "shortlist.tsv"
        seeds.write_text("guide\tchrom\tseed_start0\tseed_end0\tseed_mid0\tbranch_rank\teta\n"
                         "g\tscaffold\t89\t100\t95.5\t1\t6\n"
                         "g\tscaffold\t90\t101\t96.5\t2\t5\n"
                         "g\tscaffold\t120\t131\t123.5\t3\t4\n"
                         "g\tscaffold\t200\t211\t203.5\t4\t3\n")
        beds = [self.root / f"r{i}.bed" for i in (1, 2)]
        for path in beds:
            path.write_text("scaffold\t90\t102\n")
        support = self.root / "support.bed"
        support.write_text("scaffold\t199\t210\n")
        self.run_cmd("peaks", "overlaps", *common, "--target", "scaffold", 50, 73,
                     "--window", 5, "--summit-source", "replicates", "--support-bed", support,
                     "--shortlist", seeds, "--signal", "nCPM", "--fragments", *beds,
                     "--effective-sizes", 1000000, 1000000)
        locus, = read_rows(self.root / "overlaps/replicated_peaks.tsv")
        gene, = read_rows(self.root / "overlaps/promoter_peaks.tsv")
        self.assertEqual((locus["summit0"], locus["shortlisted_seed_count"], locus["strong_off_target"]),
                         ("120", "2", "1"))
        self.assertEqual((gene["best_branch_rank"], gene["best_eta"]), ("3", "4.0"))
        self.run_cmd("peaks", "core", *common)
        self.assertEqual(read_rows(self.root / "core/replicated_peaks.tsv")[0]["summit0"], "140")
        with self.assertRaises(SystemExit):
            self.run_cmd("peaks", "missing_fragments", *common, "--signal", "nCPM")
        with self.assertRaises(SystemExit):
            self.run_cmd("peaks", "mixed_units", *common, "--signal", "fold_enrichment",
                         "--fragments", *beds, "--effective-sizes", 1000000, 1000000)

    def test_empty_and_invalid_input(self):
        files=[self.root/"one.narrowPeak",self.root/"two.narrowPeak"]
        for f in files:f.write_text("")
        self.run_cmd("peaks","empty","--guide","g","--replicates",*files,"--pathways",self.terms)
        self.assertEqual(read_rows(self.root/"empty/promoter_peaks.tsv"),[])
        with self.assertRaises(SystemExit):
            self.run_cmd("peaks","empty","--guide","g","--replicates",*files,"--pathways",self.terms)
        files[0].write_text("scaffold\t0\t25\tno_summit\t0\t.\t3\t7\t2\t-1\n")
        with self.assertRaises(SystemExit):
            self.run_cmd("peaks","malformed","--guide","g","--replicates",*files,"--pathways",self.terms)
        self.assertFalse((self.root/"malformed").exists())


if __name__=="__main__":
    unittest.main()
