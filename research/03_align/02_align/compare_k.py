#!/usr/bin/env python3
"""Does -k truncation manufacture uniqueness? Compare the same reads at two values of k.

    python research/03_align/02_align/compare_k.py \
        --low $ALIGN_WORK/genus/bam_k50/PRJEB65589/ERR12013043.bam --low-k 50 \
        --high $ALIGN_WORK/genus/bam_k200/PRJEB65589/ERR12013043.bam

Reads  two BAMs of ONE run, aligned at two values of -k
Writes data/compare_k_<run>.tsv   per species: unique at low k, of those still unique at high k

`-k N` stops after N alignments and does NOT guarantee they are the best ones, so a read whose
first N alignments all belong to one species is counted species-unique while alignment N+1
might have belonged to another. **That is the one failure mode that invalidates the statistic
rather than weakening it**, and the aggregate counts cannot settle it: a species could lose
10,000 false uniques and gain 10,000 real ones and look unchanged.

So this walks the two BAMs read by read. For every read called species-unique at the low k, it
asks what the high k says. A read that becomes ambiguous was a FALSE unique, and the share of
those is the bias the production k carries.

Both BAMs are read-grouped in bowtie2's output order, which is the same order for the same
input, so the walk is a merge on read name rather than a join through memory.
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


def groups(bam):
    """Yield (read name, frozenset of species, n alignments), read-grouped."""
    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    current, species, count = None, set(), 0
    for line in view.stdout:
        fields = line.split("\t", 3)
        if fields[0] != current:
            if current is not None:
                yield current, frozenset(species), count
            current, species, count = fields[0], set(), 0
        species.add(fields[2].split("|", 1)[0])
        count += 1
    if current is not None:
        yield current, frozenset(species), count
    view.stdout.close()
    view.wait()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--low", required=True, help="BAM aligned at the production k")
    ap.add_argument("--high", required=True, help="BAM aligned at a much larger k")
    ap.add_argument("--low-k", type=int, default=50)
    args = ap.parse_args()

    high = {}
    for name, species, _ in groups(Path(args.high)):
        high[name] = species

    held = defaultdict(int)
    flipped = defaultdict(int)
    flipped_to = defaultdict(lambda: defaultdict(int))
    unique_total = capped_unique = capped_unique_flipped = missing = 0
    for name, species, count in groups(Path(args.low)):
        if len(species) != 1:
            continue
        unique_total += 1
        was_capped = count >= args.low_k
        capped_unique += was_capped
        only = next(iter(species))
        reference = high.get(name)
        if reference is None:
            missing += 1
            continue
        if len(reference) == 1:
            held[only] += 1
        else:
            flipped[only] += 1
            capped_unique_flipped += was_capped
            for other in reference - species:
                flipped_to[only][other] += 1

    print(f"{unique_total:,} reads unique at k={args.low_k}")
    print(f"  still unique at the high k: {sum(held.values()):,} "
          f"({sum(held.values()) / max(unique_total, 1):.3%})")
    print(f"  FALSE uniques, ambiguous at the high k: {sum(flipped.values()):,} "
          f"({sum(flipped.values()) / max(unique_total, 1):.3%})")
    print(f"  of the {capped_unique:,} that sat at the low-k ceiling, "
          f"{capped_unique_flipped:,} flipped "
          f"({capped_unique_flipped / max(capped_unique, 1):.2%})")
    if missing:
        print(f"  {missing:,} reads absent from the high-k BAM (unexpected; investigate)")

    rows = []
    for species in sorted(set(held) | set(flipped), key=lambda s: -(held[s] + flipped[s])):
        total = held[species] + flipped[species]
        worst = sorted(flipped_to[species].items(), key=lambda kv: -kv[1])[:3]
        rows.append({"species": species, "unique_low_k": total, "held": held[species],
                     "flipped": flipped[species],
                     "flipped_share": f"{flipped[species] / max(total, 1):.4f}",
                     "flipped_to": ";".join(f"{name}({n})" for name, n in worst)})
    for row in rows[:8]:
        print(f"      {row['species']:<34} {row['unique_low_k']:>9,} unique  "
              f"{row['flipped_share']} flipped  {row['flipped_to'][:46]}")

    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"compare_k_{Path(args.low).stem}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
