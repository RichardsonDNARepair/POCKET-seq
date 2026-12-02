"""Enumerate exact-8 or one-mismatch-8 plus exact-p9–p12 sites on both strands."""
import csv
import json
import re
from collections import defaultdict
from contextlib import nullcontext
from dataclasses import dataclass
from itertools import chain

import numpy as np
import pysam

from common import DATA, GeneTerms, open_text, table_writer
from energy import HeightModel
from shortlist import add_candidate, ranking_database, seed_pam_bounds, write_shortlist
import weissman

RC = str.maketrans("ACGT", "TGCA")
KEYS = ["target_chrom", "target_start0", "target_end0"]
BLOCK = 1_000_000
METRICS = ["sites", "scored_sites", "mean_eta", "sum_eta", "max_eta"]
RANK_FIELDS = ["rank_eligible_sites", "shortlist_sites", "shortlist_promoter_sites"]
SUMMARY = ["seed_8nt", "extension_p9_p12", "target_status", "excluded_intended_sites",
           "genome_perfect_matches", *["genome_" + k for k in METRICS],
           *["promoter_" + k for k in METRICS], *RANK_FIELDS, "multiple_perfect_matches"]
SITE_FIELDS = ["guide", "chrom", "start0", "end0", "strand", "sequence_5to3", "genomic_seed_8nt",
               "seed_mid0", "seed_mismatches", "branch", "full_spacer_match", "E12", "GC250",
               "callable_flank_bases", "post_PAM_base", "post1_G", "eta", "target_status",
               "promoter_gene_ids", "promoter_gene_names", "predicted_nCPM", "term_ids", "term_names"]


@dataclass
class Magnitudes:
    sites: int = 0
    scored: int = 0
    total: float = 0.0
    maximum: float = float("-inf")

    def add(self, value):
        self.sites += 1
        if value is not None:
            self.scored += 1
            self.total += value
            self.maximum = max(self.maximum, value)

    def values(self, prefix):
        numbers = (self.sites, self.scored, self.total/self.scored if self.scored else "NA",
                   self.total if self.scored or not self.sites else "NA",
                   self.maximum if self.scored else "NA")
        return dict(zip((prefix + "_" + k for k in METRICS), numbers))


def spacer(row):
    return row["guide_sequence"].strip().upper().replace("U", "T")


def read_guides(path):
    with open_text(path) as stream:
        lines = (line for line in stream if line.strip() and not line.startswith("#"))
        first = next(lines, "").rstrip("\r\n")
        if not first:
            raise ValueError(f"{path}: empty guide list")
        headings = next(csv.reader([first], delimiter="\t"))
        top5 = weissman.looks_like_top5(headings)
        if top5:
            records = csv.reader(chain([first], lines), delimiter="\t")
            rows = [weissman.read_row(fields, i) for i, fields in enumerate(records, 1)]
            headings = weissman.COLUMNS + weissman.TARGET_FIELDS
        elif "guide_sequence" in headings:
            if len(set(headings)) != len(headings) or set(headings) & set(SUMMARY):
                raise ValueError(f"{path}: duplicated or reserved column name")
            rows = list(csv.DictReader(lines, headings, delimiter="\t"))
        elif len(headings) == 1:
            rows = [{"guide_sequence": value.strip()} for value in chain([first], lines)]
            headings = ["guide_sequence"]
        else:
            raise ValueError(f"{path}: unknown table format; supply a guide_sequence header or original Weissman v2 Top5 rows")
    if "guide" not in headings:
        headings = ["guide", *headings]
        for i, row in enumerate(rows, 1):
            row["guide"] = f"guide_{i}"
    seen = set()
    for row in rows:
        if None in row or None in row.values():
            raise ValueError(f"{path}: inconsistent number of columns")
        name = row["guide"]
        if not name or name in seen:
            raise ValueError(f"Empty or duplicated guide ID: {name!r}")
        seen.add(name)
        sequence = spacer(row)
        if len(sequence) not in (19, 20):
            raise ValueError(f"{path}: {name}: spacer length is {len(sequence)} nt. Expected 19 or 20 nt. "
                             "Supply the spacer alone (5′ to 3′), excluding the PAM and cloning flanks.")
        if not re.fullmatch("[ACGT]+", sequence):
            invalid = ", ".join(repr(base) for base in sorted(set(sequence) - set("ACGT")))
            raise ValueError(f"{path}: {name}: invalid spacer character(s) {invalid}. Use A, C, G, T or U.")
        supplied = [row.get(k, "") not in {"", ".", "NA"} for k in KEYS]
        if any(supplied) and not all(supplied):
            raise ValueError(f"{name}: supply all three intended target fields or none")
        if all(supplied):
            start, end = int(row[KEYS[1]]), int(row[KEYS[2]])
            if start < 0 or end-start != 23:
                raise ValueError(f"{name}: target must be a 0-based half-open, 23-bp protospacer+PAM interval")
    if not rows:
        raise ValueError(f"{path}: no guide rows")
    return headings, rows, top5


def code(seq):
    key = 0
    for base in seq:
        key = 4*key + "ACGT".index(base)
    return key


class SeedIndex:
    def __init__(self, sequences):
        self.exact = defaultdict(list)
        self.extended = defaultdict(list)
        for seq in sorted(sequences):
            self.exact[code(seq[-8:])].append(seq)
            for i in range(8):
                for base in "ACGT":
                    if base != seq[-8:][i]:
                        variant = seq[-8:][:i] + base + seq[-8:][i+1:]
                        self.extended[code(seq[-12:-8] + variant)].append(seq)
        self.mask8 = np.zeros(4**8, dtype=bool)
        self.mask12 = np.zeros(4**12, dtype=bool)
        self.mask8[list(self.exact)] = True
        self.mask12[list(self.extended)] = True


BASE_CODE = np.full(256, 4, dtype=np.uint8)
BASE_CODE[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)


def matches(sequence, first, stop, index):
    """Yield oriented 23-mer offsets whose seed passes either branch."""
    dna = BASE_CODE[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]
    starts = np.flatnonzero((dna[first+21:stop+21] == 2) & (dna[first+22:stop+22] == 2)) + first
    if starts.size == 0:
        return
    key = np.zeros(starts.size, dtype=np.int32)
    for offset in range(8, 20):
        key = (key << 2) | (dna[starts+offset] & 3)
    key8 = key & 65535
    chosen = np.flatnonzero(index.mask8[key8] | index.mask12[key])
    for j in chosen:
        p = int(starts[j])
        site = sequence[p:p+23]
        if re.fullmatch("[ACGT]{23}", site):
            for seq in index.exact.get(key8[j], ()):
                yield p, site, seq, 0
            for seq in index.extended.get(key[j], ()):
                yield p, site, seq, 1


def scan_chrom(fa, chrom, index):
    length = fa.get_reference_length(chrom)
    for block_start in range(0, length - 22, BLOCK):
        block_end = min(block_start + BLOCK, length - 22)
        left = max(0, block_start - 250)
        right = min(length, block_end + 22 + 250)
        forward = fa.fetch(chrom, left, right).upper()
        for strand in ("+", "-"):
            if strand == "+":
                dna = forward
                first, stop = block_start - left, block_end - left
            else:
                dna = forward.translate(RC)[::-1]
                first, stop = right - block_end - 22, right - block_start - 22
            for offset, site, guide, mismatches in matches(dna, first, stop, index):
                start = left + offset if strand == "+" else right - offset - 23
                flanks = dna[max(0, offset - 250):offset] + dna[offset + 23:offset + 273]
                callable_bases = sum(flanks.count(base) for base in "ACGT")
                gc = (flanks.count("C") + flanks.count("G")) / callable_bases if callable_bases else None
                post = dna[offset + 23:offset + 24] or "N"
                yield start, strand, site, guide, mismatches, gc, callable_bases, post


def target_map(rows, fa, chosen, top5=False):
    targets = {}
    for row in rows:
        chrom = row.get("target_chrom", "")
        if chrom in {"", ".", "NA"}:
            continue
        start, end = int(row["target_start0"]), int(row["target_end0"])
        name = row["guide"]
        if chrom not in chosen or end > fa.get_reference_length(chrom):
            raise ValueError(f"{name}: intended interval outside requested reference contigs")
        forward = fa.fetch(chrom, start, end).upper()
        spacer_seq = spacer(row)[1:] if top5 else spacer(row)
        orientations = [("+", forward), ("-", forward.translate(RC)[::-1])]
        strands = [strand for strand, site in orientations if re.fullmatch("[ACGT]{21}GG", site)
                   and site[:20].endswith(spacer_seq)]
        if len(strands) != 1:
            raise ValueError(f"{name}: intended 23-mer does not uniquely match this spacer + NGG on the supplied FASTA")
        targets[name] = (chrom, start, strands[0])
    return targets


def reference_contigs(fasta, contigs, assembly, promoters):
    chosen = tuple(fasta.references) if contigs is None else contigs
    unknown = set(chosen) - set(fasta.references)
    if unknown:
        raise ValueError("Requested contigs absent from FASTA: " + ", ".join(sorted(unknown)[:8]))
    if assembly == "hg19":
        sizes = json.loads((DATA / "hg19_primary_lengths.json").read_text())
        if any(c in sizes and fasta.get_reference_length(c) != sizes[c] for c in chosen):
            raise ValueError("FASTA chromosome lengths disagree with hg19")
    missing = set(promoters.positions) - set(fasta.references)
    if missing and contigs is None:
        raise ValueError("TSS contigs absent from FASTA: " + ", ".join(sorted(missing)[:8]))
    shared = set(chosen) & promoters.positions.keys()
    if not shared or any(promoters.positions[c][-1] >= fasta.get_reference_length(c) for c in shared):
        raise ValueError("TSS coordinates or contig names disagree with the selected genome")
    return chosen


def intended_peak_bounds(guides, targets, fasta):
    peaks = {}
    for row in guides:
        guide = row["guide"]
        bounds = [row.get(key, "") for key in ("target_peak_start0", "target_peak_end0")]
        supplied = [v not in {"", ".", "NA"} for v in bounds]
        if not any(supplied):
            continue
        if not all(supplied) or guide not in targets:
            raise ValueError(f"{guide}: an intended peak needs both bounds and a verified target interval")
        start, end = map(int, bounds)
        chrom, target, _ = targets[guide]
        if not (0 <= start < end <= fasta.get_reference_length(chrom) and start < target+23 and target < end):
            raise ValueError(f"{guide}: intended peak must be on the reference and overlap the intended target")
        peaks[guide] = (chrom, start, end)
    return peaks


def overlaps_intended_peak(peak, chrom, left, right):
    return peak is not None and peak[0] == chrom and peak[1] < right and left < peak[2]


def enumerate_sites(fasta, contigs, by_sequence, targets, peaks, model, promoters, window, scope, writer, db, gene_terms):
    genome, proximal = defaultdict(Magnitudes), defaultdict(Magnitudes)
    perfect, excluded = defaultdict(int), defaultdict(int)
    index = SeedIndex(by_sequence)
    for contig_index, chrom in enumerate(contigs):
        for start, strand, site, spacer_seq, mismatches, gc, callable_bases, post in scan_chrom(fasta, chrom, index):
            energy = model.e12(spacer_seq, site)
            eta = model.eta(energy, gc, post) if gc is not None else None
            full_match = site[:20].endswith(spacer_seq)
            left, right = seed_pam_bounds(start, strand)
            center = start + (15.5 if strand == "+" else 6.5)
            nearby = promoters.near(chrom, center, window)
            for guide in by_sequence[spacer_seq]:
                intended = targets.get(guide) == (chrom, start, strand)
                status = "intended" if intended else ("off_target" if guide in targets else "unknown")
                perfect[guide] += int(full_match)
                if intended:
                    excluded[guide] += 1
                else:
                    genome[guide].add(eta)
                    if nearby:
                        proximal[guide].add(eta)

                if (db is not None and eta is not None and not intended
                        and not overlaps_intended_peak(peaks.get(guide), chrom, left, right)):
                    add_candidate(db, guide, contig_index, start, strand, eta, site, mismatches, energy, gc, post,
                                  full_match, status)

                if scope != "all" and not (scope == "promoter" and nearby):
                    continue
                writer.writerow(dict(guide=guide, chrom=chrom, start0=start, end0=start+23, strand=strand,
                    sequence_5to3=site, genomic_seed_8nt=site[12:20], seed_mid0=center, seed_mismatches=mismatches,
                    branch="exact8" if mismatches == 0 else "one_mm_plus_exact_p9_p12",
                    full_spacer_match=int(full_match), E12=energy, GC250=gc if gc is not None else "NA",
                    callable_flank_bases=callable_bases, post_PAM_base=post, post1_G=int(post == "G"),
                    eta=eta if eta is not None else "NA", predicted_nCPM=2**eta if eta is not None else "NA",
                    target_status=status, **gene_terms.site_fields(nearby)))
    return genome, proximal, perfect, excluded


def run(args, out, promoters, contigs):
    headings, guides, top5 = read_guides(args.guides)
    scope = args.emit_sites or ("none" if top5 else "promoter")
    gene_terms = GeneTerms(args.pathways if scope != "none" else None)
    by_sequence = defaultdict(list)
    for row in guides:
        by_sequence[spacer(row)].append(row["guide"])
    if not args.fasta.is_file() or not args.fasta.with_name(args.fasta.name+".fai").is_file():
        raise ValueError("Provide a FASTA with its .fai index (create with pysam.faidx or samtools faidx)")

    model = HeightModel()
    bulk = scope == "none" and len(by_sequence) >= 1000
    rank_counts = {}
    with pysam.FastaFile(str(args.fasta)) as fasta, table_writer(out / "sites.tsv.gz", SITE_FIELDS) as writer:
        chosen = reference_contigs(fasta, contigs, args.assembly, promoters)
        if top5:
            weissman.resolve_targets(guides, fasta, set(chosen), promoters, args.assembly)
        targets = target_map(guides, fasta, set(chosen), top5)
        peaks = intended_peak_bounds(guides, targets, fasta)
        if bulk:
            from library_summary import summarize
            genome, proximal, perfect, excluded = summarize(fasta, chosen, guides, targets, promoters, args.window, model)
        else:
            ranking = nullcontext(None) if scope == "none" else ranking_database()
            with ranking as db:
                genome, proximal, perfect, excluded = enumerate_sites(
                    fasta, chosen, by_sequence, targets, peaks, model, promoters, args.window, scope, writer, db, gene_terms)
                if db is not None:
                    names = [row["guide"] for row in guides]
                    rank_counts = write_shortlist(db, out / "shortlist.tsv.gz", names, chosen, promoters, args.window, gene_terms)

    with table_writer(out / "guide_summary.tsv", headings + SUMMARY) as writer:
        for row in guides:
            guide = row["guide"]
            seq = spacer(row)
            if guide in targets and excluded[guide] != 1:
                raise ValueError(f"{guide}: expected exactly one verified intended site")
            writer.writerow(dict(row, seed_8nt=seq[-8:], extension_p9_p12=seq[-12:-8],
                target_status="specified" if guide in targets else "unknown", excluded_intended_sites=excluded[guide],
                genome_perfect_matches=perfect[guide], multiple_perfect_matches=int(perfect[guide] > 1),
                **genome[guide].values("genome"),
                **proximal[guide].values("promoter"), **dict(zip(RANK_FIELDS, rank_counts.get(guide, ("NA",)*3)))))
    return dict(model=model.model_id, contigs_scanned=chosen, guide_rows=len(guides), unique_spacers=len(by_sequence),
                original_weissman_top5=top5, exact_word_summary=bulk, emitted_site_scope=scope,
                shortlist_fraction=0.05 if scope != "none" else None, supplied_intended_peaks=len(peaks))
