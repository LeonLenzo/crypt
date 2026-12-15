#!/usr/bin/env python3
"""What is actually in a BAM: reads per species, unique against ambiguous, and the -k ceiling.

    python research/03_align/02_align/bam_composition.py --label pleosporaceae --limit 3
    python research/03_align/02_align/bam_composition.py --bam path/to/ERR12013040.bam

Reads  $ALIGN_WORK/<label>/bam/<project>/<run>.bam

Needs python 3.11 (`module load python/3.11.6`), as every script in this repo does. Setonix'
system `python3` is **3.6.15**, where `subprocess.Popen(text=...)` and `Path.unlink(missing_ok=)`
do not exist, and the jobs that ran before this was noticed were working by luck rather than by
compatibility: the missing calls were on error paths nothing had taken yet.
Writes data/composition_<label>.tsv   run x species: reads unique, reads ambiguous, alignments

**This is QC, not the statistic.** `03_assign` owns the three presence facts (species-unique
reads, gene breadth, positional spread) and will compute them properly, with the length floor
on breadth and the gene-level aggregation. What this answers is the question that has to be
answered BEFORE spending 21 job-hours: are fungal reads present in usable numbers, is the host
absorbing the bulk of what aligns, and is the `-k` ceiling being hit.

A 9% overall alignment rate against CDS is not obviously wrong and is not obviously right. CDS
references hold no UTRs, no introns and no rRNA, and a wheat RNA-seq library is mostly those,
so most reads SHOULD fail to align end-to-end. What would be wrong is the host failing to
absorb the reads that do align, or the fungal share being too thin to adjudicate a congener
cluster. Those are different failures and only a tally separates them.

THE CEILING RATE IS THE ONE THAT INVALIDATES RATHER THAN WEAKENS. A read reported at exactly
`-k` alignments was truncated, so its species set is a floor rather than a fact, and a read
truncated inside one species counts as unique when it may not be.
"""

import argparse
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data"


def read_groups(bam):
    """Yield (read name, [species slugs], n alignments) per read, in BAM order."""
    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    current, species, count = None, set(), 0
    for line in view.stdout:
        fields = line.split("\t", 3)
        name, reference = fields[0], fields[2]
        if name != current:
            if current is not None:
                yield current, species, count
            current, species, count = name, set(), 0
        species.add(reference.split("|", 1)[0])
        count += 1
    if current is not None:
        yield current, species, count
    view.stdout.close()
    view.wait()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", default="pleosporaceae")
    ap.add_argument("--bam", action="append", help="measure these BAMs instead")
    ap.add_argument("--limit", type=int, help="stop after this many BAMs")
    ap.add_argument("-k", type=int, default=20, help="the -k the BAMs were made with")
    args = ap.parse_args()

    bams = ([Path(b) for b in args.bam] if args.bam
            else sorted((C.ALIGN_WORK / args.label / "bam").rglob("*.bam")))
    bams = [b for b in bams if not b.name.endswith(".tmp.bam")][:args.limit]
    if not bams:
        sys.exit("no BAMs found")

    rows = []
    for bam in bams:
        unique = defaultdict(int)
        ambiguous = defaultdict(int)
        alignments = defaultdict(int)
        reads = capped = 0
        for _, species, count in read_groups(bam):
            reads += 1
            capped += count >= args.k
            for name in species:
                alignments[name] += 1
            if len(species) == 1:
                unique[next(iter(species))] += 1
            else:
                for name in species:
                    ambiguous[name] += 1
        host = "triticum_aestivum"
        fungal_reads = sum(v for k, v in unique.items() if k != host)
        print(f"{bam.name}: {reads:,} aligned reads, "
              f"{capped / max(reads, 1):.2%} at the -k ceiling")
        print(f"  host unique {unique.get(host, 0):,} "
              f"({unique.get(host, 0) / max(reads, 1):.1%}), "
              f"fungal unique {fungal_reads:,} "
              f"({fungal_reads / max(reads, 1):.1%})")
        top = sorted(((v, k) for k, v in unique.items() if k != host), reverse=True)[:6]
        for value, name in top:
            print(f"      {name:<34} {value:>8,} unique  {ambiguous.get(name, 0):>8,} ambiguous")
        for name in set(unique) | set(ambiguous):
            rows.append({"run": bam.stem, "species": name, "unique": unique.get(name, 0),
                         "ambiguous": ambiguous.get(name, 0),
                         "reads_in_bam": reads, "ceiling_share": f"{capped / max(reads, 1):.4f}"})

    # The filename follows the BAMs, not --label: a sweep measuring bam_k50/ under the genus
    # index was overwriting composition_pleosporaceae.tsv, which is how a table ends up
    # describing something other than its own name.
    OUT.mkdir(parents=True, exist_ok=True)
    # THE RUN IS IN THE FILENAME, because four array tasks measuring four runs all wrote
    # composition_genus_bam_k50.tsv and the last one won: three runs' tables were lost and only
    # the logs kept their numbers. One author per file is the same rule the manifests run on.
    if args.bam:
        tag = bams[0].parent.parent.name             # bam, bam_k50, ...
        index = bams[0].parent.parent.parent.name    # genus, pleosporaceae
        runs = sorted({b.stem for b in bams})
        suffix = runs[0] if len(runs) == 1 else f"{len(runs)}runs"
        label = f"{index}_{tag}_{suffix}"
    else:
        label = args.label
    out = OUT / f"composition_{label}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
