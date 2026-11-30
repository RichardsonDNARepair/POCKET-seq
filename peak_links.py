"""Direct genomic overlaps used to evaluate replicated ChIP peaks."""
import json
import math
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass

from common import open_text, table_rows


@dataclass(frozen=True, order=True)
class SelectedSeed:
    start: int
    rank: int
    eta: float
    midpoint: float


class ShortlistIndex:
    def __init__(self, path, guide, assembly=None):
        provenance = path.parent / "run.json"
        if assembly is not None and provenance.is_file():
            recorded = json.loads(provenance.read_text()).get("arguments", {}).get("assembly")
            if recorded and recorded != assembly:
                raise ValueError(f"{path}: shortlist assembly {recorded} differs from peak assembly {assembly}")
        seeds = defaultdict(list)
        fields = ["guide", "chrom", "seed_start0", "seed_end0", "seed_mid0", "branch_rank", "eta"]
        for row in table_rows(path, fields):
            if row["guide"] != guide:
                continue
            start, end = int(row["seed_start0"]), int(row["seed_end0"])
            seed = SelectedSeed(start, int(row["branch_rank"]), float(row["eta"]), float(row["seed_mid0"]))
            if (start < 0 or end-start != 11 or not start <= seed.midpoint < end
                    or seed.rank < 1 or not math.isfinite(seed.eta)):
                raise ValueError(f"{path}: invalid seed footprint, rank or score for {guide}")
            seeds[row["chrom"]].append(seed)
        if not seeds:
            summary = path.parent / "guide_summary.tsv"
            if not summary.is_file() or not any(
                    r["guide"] == guide and r["shortlist_sites"] == "0"
                    for r in table_rows(summary, ["guide", "shortlist_sites"])):
                raise ValueError(f"{path}: guide {guide!r} absent; a zero-site guide needs its adjacent guide_summary.tsv")
        self.seeds = {chrom: sorted(items) for chrom, items in seeds.items()}
        self.starts = {chrom: [s.start for s in items] for chrom, items in self.seeds.items()}

    def overlaps(self, chrom, start, end):
        starts = self.starts.get(chrom, ())
        first = bisect_left(starts, start - 10)
        last = bisect_left(starts, end)
        return self.seeds.get(chrom, ())[first:last]


class SupportIntervals:
    """Union of already mapped, same-guide external support intervals."""
    def __init__(self, path):
        intervals = defaultdict(list)
        with open_text(path) as stream:
            for number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                fields = line.split()
                if len(fields) < 3:
                    raise ValueError(f"{path}:{number}: expected a BED interval")
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                if not 0 <= start < end:
                    raise ValueError(f"{path}:{number}: invalid BED interval")
                intervals[chrom].append((start, end))
        self.starts, self.ends = {}, {}
        for chrom, rows in intervals.items():
            starts, ends = [], []
            for start, end in sorted(rows):
                if ends and start <= ends[-1]:
                    ends[-1] = max(ends[-1], end)
                else:
                    starts.append(start)
                    ends.append(end)
            self.starts[chrom], self.ends[chrom] = starts, ends

    def overlaps(self, chrom, start, end):
        previous = bisect_left(self.starts.get(chrom, ()), end) - 1
        return previous >= 0 and self.ends[chrom][previous] > start
