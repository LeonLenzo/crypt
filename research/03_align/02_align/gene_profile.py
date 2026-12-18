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
    ap.add_argument("--species", help="species slug, as in the tag")
    ap.add_argument("--gene")
    ap.add_argument("--top", type=int,
                    help="profile the N busiest (species, gene) pairs in this run's census "
                         "instead of one named gene, in the SAME pass over the BAM")
    ap.add_argument("--exclude", action="append", default=[],
                    help="species slug to leave out of --top ranking; the host otherwise fills "
                         "it, having 52 genes above 10,000 reads where the fungi have 11")
    ap.add_argument("--index", default="genus")
    args = ap.parse_args()
    if not args.top and not (args.species and args.gene):
        sys.exit("pass --species with --gene, or --top N to take them from the census")

    bam = Path(args.bam)
    run = bam.stem

    # THE TARGETS. --top reads them off the census so the busiest piles are profiled without
    # anybody naming them, which is the point: the sink that was noticed is not the only one.
    if args.top:
        census = DATA / f"census_genes_{run}.tsv"
        if not census.exists():
            sys.exit(f"no census at {census} — run gene_census.py --bam {bam} first")
        rows = sorted((r for r in csv.DictReader(open(census, newline="", encoding="utf-8"),
                                                 delimiter="\t")
                       if r["species"] not in set(args.exclude)),
                      key=lambda r: -int(r["reads"]))
        targets = [(r["species"], r["gene"]) for r in rows[:args.top]]
    else:
        targets = [(args.species, args.gene)]

    transcripts = C.ALIGN_WORK / args.index / "transcripts.tsv"
    want = set(targets)
    tag_target, length_of = {}, {}
    with open(transcripts, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp = row["tag"].split("|", 1)[0]
            key = (sp, row["gene"])
            if key in want:
                tag_target[row["tag"]] = key
                length_of[row["tag"]] = int(row["length"])
    missing = want - set(tag_target.values())
    for sp, gene in sorted(missing):
        print(f"  note: no transcript of {gene} tagged {sp}, skipped")
    if not tag_target:
        sys.exit("none of the requested genes are in the index")

    depth = {t: [0] * (length_of[t] + 1) for t in tag_target}
    depth_all = {t: [0] * (length_of[t] + 1) for t in tag_target}
    starts = defaultdict(lambda: defaultdict(int))
    reads_on = defaultdict(int)
    species_reads = defaultdict(int)

    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    current, hits = None, []

    def flush(records):
        # EVERY read that touches a target transcript counts once in depth_all, whether or not
        # it is species-unique. The difference between the two tracks is the uniqueness filter
        # made visible: a dip present in unique depth and absent in all depth is a window this
        # statistic removed, not a window the library failed to sequence.
        seen_all = set()
        for tag, pos, cigar in records:
            if tag in tag_target and tag not in seen_all:
                seen_all.add(tag)
                span = ref_span(cigar) or 1
                arr = depth_all[tag]
                for i in range(pos, min(pos + span, len(arr))):
                    arr[i] += 1
        species = {r[0].split("|", 1)[0] for r in records}
        if len(species) != 1:
            return
        sp = next(iter(species))
        species_reads[sp] += 1
        seen = set()
        for tag, pos, cigar in records:
            key = tag_target.get(tag)
            if key is None or key[0] != sp or key in seen:
                continue
            seen.add(key)                 # ONE READ, ONE VOTE per gene
            span = ref_span(cigar) or 1
            arr = depth[tag]
            for i in range(pos, min(pos + span, len(arr))):
                arr[i] += 1
            starts[tag][pos] += 1
            reads_on[key] += 1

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

    DATA.mkdir(parents=True, exist_ok=True)
    print(f"{run}: {len(tag_target):,} transcripts over {len(want):,} requested genes")
    for tag, (sp, gene) in sorted(tag_target.items(), key=lambda kv: -reads_on[kv[1]]):
        arr = depth[tag][1:]
        n = len(arr)
        total = sum(arr)
        if not total:
            continue
        covered = sum(1 for d in arr if d) / n
        med = statistics.median(arr)
        peak = max(arr)
        peak_at = arr.index(peak) + 1
        ordered = sorted(arr, reverse=True)
        decile = sum(ordered[:max(1, n // 10)]) / total
        share = reads_on[(sp, gene)] / max(species_reads[sp], 1)
        print(f"  {sp} {gene}  {n} bp, {reads_on[(sp, gene)]:,} reads "
              f"({share:.1%} of the species)")
        print(f"    covered {covered:.1%}  gini {gini(arr):.3f}  "
              f"top decile {decile:.1%}  peak {peak:,}x at {peak_at}, median {med:,.0f}x")
        out = DATA / f"profile_{sp}_{gene}_{run}.tsv"
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(("species", "gene", "transcript", "position", "depth", "depth_all",
                        "read_starts"))
            allarr = depth_all[tag][1:]
            for i, d in enumerate(arr, 1):
                w.writerow((sp, gene, tag, i, d, allarr[i - 1], starts[tag].get(i, 0)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
