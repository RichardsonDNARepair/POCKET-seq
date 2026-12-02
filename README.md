# POCKET-seq

POCKET-seq scores candidate dCas9-KRAB binding sites from guide sequences and ranks observed promoter binding from replicate MACS3 peak calls. This release uses the manuscript’s 18,789 hg19 RefSeq Select TSSs and frozen four-component η score.

## Getting started

The examples below assume a terminal opened in this directory. The peak command uses the Python standard library (Python 3.10 or later). To scan guide sequences or run the tests, install the dependencies in a Python 3.12 environment.

```sh
python3 -m pip install -r requirements-tested.txt
python3 -m unittest discover -s tests -v
```

**Score guide sequences.** Supply a plain text file with one 19- or 20-nt guide per line (5′ to 3′, without PAM), or a TSV with a `guide_sequence` column. Provide the hg19 FASTA and its adjacent `.fai` index. This example uses the five in-house guides and writes the genome-wide Figure 3G shortlist and an annotated summary for each guide.

```sh
python3 pocketseq.py guides --assembly hg19 --fasta /path/to/hg19.fa \
  --guides examples/guides.tsv --out guide_results
```

The scanner requires NGG on either strand and either an exact p1–p8 match or one mismatch at p1–p8 with an exact p9–p12 match. Position p1 is nearest the PAM. Within each guide, it ranks eligible genomic sites by the frozen η score and retains the top 5% before assigning promoters within ±1 kb. `shortlist.tsv.gz` contains the ranked sites, including sites outside promoters. `guide_summary.tsv` gives counts, mean η and sum η for all branch-passing sites genome-wide and near promoters, plus counts for the shortlist.

Both site tables flag matches to all supplied spacer bases (19/19 or 20/20) with `full_spacer_match`. The shortlist ranks exact copies at other loci by η along with partial matches. The verified target and an optional intended ChIP peak are excluded from ranking. Use `--emit-sites all` to see every match. In `guide_summary.tsv`, `multiple_perfect_matches` flags guides with two or more exact genomic matches.

For a worked example with three exact hg19 matches, use `examples/multiple_perfect_matches.tsv` (an ABCC6 guide from Weissman CRISPRi v2 Top5) with `--emit-sites all`.

When you supply a guide sequence, the default site table (`sites.tsv.gz`) contains every branched seed match within ±1 kb of an annotated TSS. It and the genome-wide top-5% table (`shortlist.tsv.gz`) include `term_ids` and `term_names` for each linked promoter gene. hg19 uses the bundled GO Biological Process annotations automatically. Use `--pathways` for a custom gene-to-term table.

**Rank observed ChIP peaks.** This self-contained example uses MACS3 fold enrichment. The guide and its intended target specify which peaks are off-target.

```sh
python3 pocketseq.py peaks --assembly hg19 --guide SOCS3g1 \
  --replicates examples/SOCS3g1_rep1.narrowPeak examples/SOCS3g1_rep2.narrowPeak \
  --pooled examples/SOCS3g1_pooled.narrowPeak --target chr17 76356103 76356126 \
  --signal fold_enrichment --out peak_results
```

For manuscript heights, use `--signal nCPM`, one QC-filtered fragment BED per replicate in `--fragments`, and the matching background-normalized library sizes in `--effective-sizes`. `replicated_peaks.tsv` contains one row per genome-wide locus. `promoter_peaks.tsv` ranks promoter-linked loci by replicate-geometric-mean signal and gives gene and GO annotations. `intended_promoters.tsv` holds qualifying intended controls.

The peak tables include the following columns when the run supplies their inputs.

| Column | Input required | Meaning |
| --- | --- | --- |
| `strong_off_target` | nCPM and `--target` | Flags the strongest 5% of replicated off-target loci for the guide, rounded up. |
| `shortlisted_seed_count` | `--shortlist` | Number of shortlisted seed–PAM footprints overlapping the peak. Zero means none overlap. |
| `best_branch_rank`, `best_eta` | `--shortlist` | Genome-wide rank and η of the highest-ranked overlap whose seed midpoint qualifies at the linked TSS. These appear in the two promoter tables. An eligible overlap is required for a numeric value. |

Use `--shortlist guide_results/shortlist.tsv.gz` to link the two example runs. When reading output across releases or input modes, select columns by header name. The manuscript evaluated RNA effects separately using gene-level differential-expression results. [Detailed usage and verification](USAGE.txt)

## Annotation sources

The bundled TSS table uses the representative RefSeq transcript start for genes that mapped unambiguously to the GENCODE v19 RNA annotation on hg19 primary nuclear chromosomes. [NCBI annotation release 105.20220307](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Homo_sapiens/105.20220307/) · [GENCODE v19](https://www.gencodegenes.org/human/release_19.html)

The bundled GO lookup is derived from the Gene Ontology Consortium’s human annotations (2023-04-02) and GO Basic ontology (2023-04-01). [Gene Ontology Consortium](https://geneontology.org/)
