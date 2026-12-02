"""Per-guide genome-wide ranking for the Figure 3G shortlist."""
import sqlite3
from collections import Counter
from contextlib import contextmanager, closing

from common import table_writer


def seed_pam_bounds(start, strand):
    """Return the half-open 11-bp seed-plus-PAM interval."""
    left = start + 12 if strand == "+" else start
    return left, left + 11


@contextmanager
def ranking_database():
    # SQLite keeps the genome-wide sort off the Python heap.
    with closing(sqlite3.connect("")) as db:
        db.execute("""CREATE TABLE candidate (
            guide TEXT, contig INTEGER, start INTEGER, strand TEXT, eta REAL,
            sequence TEXT, mismatches INTEGER, e12 REAL, gc REAL, post TEXT,
            full_spacer_match INTEGER, target_status TEXT
        )""")
        yield db


def add_candidate(db, guide, contig, start, strand, eta, sequence, mismatches, e12, gc, post, full_match, status):
    db.execute("INSERT INTO candidate VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
               (guide, contig, start, strand, eta, sequence, mismatches, e12, gc, post, full_match, status))


def write_shortlist(db, path, guides, contigs, promoters, window, gene_terms):
    db.execute("CREATE INDEX site_rank ON candidate (guide, eta DESC, contig, start, strand)")
    eligible = dict(db.execute("SELECT guide, COUNT(*) FROM candidate GROUP BY guide"))
    selected, proximal = Counter(), Counter()
    fields = ["guide", "branch_rank", "chrom", "start0", "end0", "strand", "seed_start0",
              "seed_end0", "seed_mid0", "sequence_5to3", "seed_mismatches", "E12", "GC250",
              "post1_G", "eta", "predicted_nCPM", "promoter_gene_ids", "promoter_gene_names", "term_ids", "term_names",
              "full_spacer_match", "target_status"]
    with table_writer(path, fields) as writer:
        for guide in guides:
            budget = round(eligible.get(guide, 0) / 20)
            rows = db.execute("""SELECT contig, start, strand, eta, sequence, mismatches, e12, gc, post,
                    full_spacer_match, target_status
                FROM candidate WHERE guide = ? ORDER BY eta DESC, contig, start, strand LIMIT ?""",
                (guide, budget))
            for rank, (contig, start, strand, eta, seq, mm, e12, gc, post, full_match, status) in enumerate(rows, 1):
                chrom = contigs[contig]
                left, right = seed_pam_bounds(start, strand)
                center = start + (15.5 if strand == "+" else 6.5)
                nearby = promoters.near(chrom, center, window)
                writer.writerow(dict(guide=guide, branch_rank=rank, chrom=chrom, start0=start,
                    end0=start+23, strand=strand, seed_start0=left, seed_end0=right, seed_mid0=center,
                    sequence_5to3=seq, seed_mismatches=mm, E12=e12, GC250=gc, post1_G=int(post == "G"),
                    eta=eta, predicted_nCPM=2**eta, full_spacer_match=full_match, target_status=status,
                    **gene_terms.site_fields(nearby)))
                selected[guide] += 1
                proximal[guide] += bool(nearby)
    return {guide: (eligible.get(guide, 0), selected[guide], proximal[guide]) for guide in guides}
