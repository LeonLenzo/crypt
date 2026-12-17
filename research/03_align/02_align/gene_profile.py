#!/usr/bin/env python3
"""Per-base depth along ONE gene, from the species-unique reads of ONE BAM.

    python research/03_align/02_align/gene_profile.py \
        --bam $ALIGN_WORK/genus/bam_k50/PRJNA722004/SRR14239691.bam \
        --species puccinia_graminis --gene PGT21_000609

Reads  the BAM, and $ALIGN_WORK/<index>/transcripts.tsv for the transcript -> gene map
Writes data/profile_<species>_<gene>_<run>.tsv    per base: position, depth

## WHY THIS EXISTS: span_covered CANNOT ANSWER THE QUESTION IT LOOKS LIKE IT ANSWERS

`species_evidence.py` reports `span_covered` = (max start - min start) / length, and on
PGT21_000609 that reads 0.911 in the host-only library against 0.168-0.202 in the libraries
where the screen called *P. graminis* -- which inverts if taken as evenness. It is not
evenness. It is the RANGE of two order statistics, so it rises monotonically with the number
of reads: 110,583 reads on a 660 bp transcript saturate it, 4 reads cannot. Comparing it
across libraries that differ 25,000-fold in depth compares their depths.

Evenness needs every base, not two extremes. So this walks the CIGAR of each species-unique
read and builds the actual depth array, then reports the shape of it:

    covered       fraction of bases with any read at all
    gini          0 = perfectly even, 1 = all depth on one base
    top decile    share of total depth in the busiest 10% of positions
    peak/median   how tall the tallest base is against the typical one

A conserved domain pulling cross-mapped traffic is a narrow peak with bare flanks. A
transcribed gene is broad, and its unevenness is the ordinary unevenness of coverage.

ONE READ IS COUNTED ONCE. At -k 50 a read carries up to 50 records; its first record on the
target gene is the one that counts, which is the same attribution species_evidence.py makes.
"""

import argparse
import csv
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# CIGAR operations that advance along the reference.
REF_CONSUMING = set("MDN=X")


def ref_span(cigar):
    """Reference bases consumed, from the CIGAR string."""
    n, total = 0, 0
    for ch in cigar:
        if ch.isdigit():
            n = n * 10 + int(ch)
        else:
            if ch in REF_CONSUMING:
                total += n
            n = 0
    return total


def gini(values):
    """0 for a flat profile, 1 for all of the depth on a single base."""
    xs = sorted(values)
    n = len(xs)
    total = sum(xs)
    if not total:
        return 0.0
    cum = 0
    for i, x in enumerate(xs, 1):
        cum += i * x
    return (2 * cum) / (n * total) - (n + 1) / n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--species", required=True, help="species slug, as in the tag")
    ap.add_argument("--gene", required=True)
    ap.add_argument("--index", default="genus")
    args = ap.parse_args()

    bam = Path(args.bam)
    transcripts = C.ALIGN_WORK / args.index / "transcripts.tsv"
    targets, length_of = set(), {}
    with open(transcripts, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["tag"].startswith(args.species + "|") and row["gene"] == args.gene:
                targets.add(row["tag"])
                length_of[row["tag"]] = int(row["length"])
    if not targets:
        sys.exit(f"no transcript of {args.gene} tagged {args.species} in {transcripts}")

    depth = {t: [0] * (length_of[t] + 1) for t in targets}
    starts = defaultdict(int)
    reads_on_gene = 0
    unique_reads = 0

    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    current, hits = None, []

    def flush(records):
        nonlocal reads_on_gene, unique_reads
        species = {r[0].split("|", 1)[0] for r in records}
        if len(species) != 1 or next(iter(species)) != args.species:
            return
        unique_reads += 1
        for tag, pos, cigar in records:
            if tag in targets:          # FIRST record on the gene, then stop: one read, one vote
                span = ref_span(cigar) or 1
                arr = depth[tag]
                end = min(pos + span, len(arr))
                for i in range(pos, end):
                    arr[i] += 1
                starts[pos] += 1
                reads_on_gene += 1
                return

    for line in view.stdout:
        f = line.rstrip("\n").split("\t")
        name, reference, pos, cigar = f[0], f[2], int(f[3]), f[5]
        if name != current:
            if current is not None:
                flush(hits)
            current, hits = name, []
        hits.append((reference, pos, cigar))
    if current is not None:
        flush(hits)
    view.stdout.close()
    view.wait()

    if not reads_on_gene:
        print(f"{args.gene} in {bam.name}: no species-unique reads on this gene")
        return 0

    print(f"{args.species} {args.gene} in {bam.name}")
    print(f"  species-unique reads on the gene  {reads_on_gene:,} "
          f"of {unique_reads:,} for the species ({reads_on_gene / unique_reads:.1%})")
    DATA.mkdir(parents=True, exist_ok=True)
    out = DATA / f"profile_{args.species}_{args.gene}_{bam.stem}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("transcript", "position", "depth", "read_starts"))
        for tag in sorted(targets):
            arr = depth[tag][1:]
            n = len(arr)
            covered = sum(1 for d in arr if d) / n
            med = statistics.median(arr)
            peak = max(arr)
            peak_at = arr.index(peak) + 1
            ordered = sorted(arr, reverse=True)
            decile = sum(ordered[:max(1, n // 10)]) / max(sum(arr), 1)
            print(f"  {tag.split('|')[-1]}  {n} bp")
            print(f"    covered        {covered:.1%} of bases carry any read")
            print(f"    gini           {gini(arr):.3f}   (0 flat, 1 all on one base)")
            print(f"    top decile     {decile:.1%} of depth in the busiest 10% of positions")
            print(f"    peak           {peak:,}x at base {peak_at}, median {med:,.0f}x"
                  + (f", peak/median {peak / med:.1f}" if med else ""))
            for i, d in enumerate(arr, 1):
                w.writerow((tag, i, d, starts.get(i, 0) if len(targets) == 1 else ""))
    print(f"  wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
