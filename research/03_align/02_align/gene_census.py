#!/usr/bin/env python3
"""Every gene in the index that any read landed on, with the shape of the pile on it.

    python research/03_align/02_align/gene_census.py --bam .../SRR14239691.bam
    python research/03_align/02_align/gene_census.py --bam ... --min-reads 50

Reads  the BAM, and $ALIGN_WORK/<index>/transcripts.tsv for the transcript -> gene map
Writes data/census_genes_<run>.tsv     one row per (species, gene) with reads on it
       data/census_species_<run>.tsv   one row per species: genes touched, reads, top-gene share

## WHAT THIS IS FOR

`PGT21_000609` collects 110,583 of the 114,702 *P. graminis*-unique reads in SRR14239691, an
uninoculated plant, and 99.5% of those reads cover ONE BASE. The same ~70 bp window takes
48-68% of the gene's depth in every other library in the test set, including the two where the
screen genuinely called the species. So the window is a property of the REFERENCE, present
everywhere, and it is only decisive where nothing real sits underneath it. Masking it is the
module's problem, and masking it requires finding all of them rather than the one that was
noticed.

## THE SCREENING STATISTIC IS BINNED, THE CONFIRMATION IS NOT

Finding peaks across every species at once cannot afford a per-base array for every gene, so
each transcript is divided into `--bins` equal bins and only the bin counts are kept: 32 ints
per touched gene. `top_bin_share` is then the fraction of the gene's reads whose start falls
in its busiest bin, which is scale-free and therefore comparable across a 25,000-fold range of
depth -- unlike `covered` or `span_covered`, both of which rise with read count by construction
and both of which misled this analysis before they were understood.

A gene flagged here is then CONFIRMED with `gene_profile.py`, which walks every base. Screening
wide and cheap, confirming narrow and exact, is the same split the module uses everywhere.

## ONE READ, ONE VOTE, AND THE SPECIES RULE IS species_evidence.py's

A read counts for a species only if every one of its alignments belongs to that species, which
is the project's species-unique rule; at -k 50 the first record on the winning gene is the one
attributed. Reads that are ambiguous ACROSS species are counted once in `ambiguous_reads` for
the run and attributed to nothing, because a read with two homes is evidence about the index
rather than about any organism in it.
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--index", default="genus")
    ap.add_argument("--bins", type=int, default=32,
                    help="bins per transcript for the concentration screen (default 32)")
    ap.add_argument("--min-reads", type=int, default=10,
                    help="genes below this many reads are summarised, not listed (default 10)")
    args = ap.parse_args()

    bam = Path(args.bam)
    transcripts = C.ALIGN_WORK / args.index / "transcripts.tsv"
    gene_of, species_of, length_of = {}, {}, {}
    with open(transcripts, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tag = row["tag"]
            gene_of[tag] = row["gene"] or tag
            species_of[tag] = tag.split("|", 1)[0]
            length_of[tag] = int(row["length"])
    print(f"{len(gene_of):,} transcripts in the {args.index} index")

    import subprocess
    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)

    # (species, gene) -> [reads, length, bin counts]
    genes = {}
    unique_reads = 0
    ambiguous_reads = 0
    total_reads = 0

    def flush(records):
        nonlocal unique_reads, ambiguous_reads
        species = {species_of.get(r[0], r[0].split("|", 1)[0]) for r in records}
        if len(species) != 1:
            ambiguous_reads += 1
            return
        unique_reads += 1
        sp = next(iter(species))
        tag, pos = records[0]
        gene = gene_of.get(tag, tag)
        length = length_of.get(tag, 0)
        key = (sp, gene)
        e = genes.get(key)
        if e is None:
            e = genes[key] = [0, length, [0] * args.bins]
        e[0] += 1
        if length:
            b = min(args.bins - 1, (pos - 1) * args.bins // length)
            e[2][b] += 1

    current, hits = None, []
    for line in view.stdout:
        f = line.rstrip("\n").split("\t", 4)
        name, reference, pos = f[0], f[2], int(f[3])
        if name != current:
            if current is not None:
                flush(hits)
                total_reads += 1
            current, hits = name, []
        hits.append((reference, pos))
    if current is not None:
        flush(hits)
        total_reads += 1
    view.stdout.close()
    view.wait()

    run = bam.stem
    DATA.mkdir(parents=True, exist_ok=True)

    by_species = defaultdict(lambda: {"genes": 0, "reads": 0, "top_gene": ("", 0)})
    for (sp, gene), (reads, length, bins) in genes.items():
        s = by_species[sp]
        s["genes"] += 1
        s["reads"] += reads
        if reads > s["top_gene"][1]:
            s["top_gene"] = (gene, reads)

    out_g = DATA / f"census_genes_{run}.tsv"
    listed = 0
    with open(out_g, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("species", "gene", "reads", "transcript_length", "top_bin_share",
                    "bins_occupied", "species_reads", "share_of_species"))
        for (sp, gene), (reads, length, bins) in sorted(
                genes.items(), key=lambda kv: -kv[1][0]):
            if reads < args.min_reads:
                continue
            listed += 1
            occupied = sum(1 for b in bins if b)
            w.writerow((sp, gene, reads, length,
                        f"{max(bins) / reads:.4f}", occupied,
                        by_species[sp]["reads"],
                        f"{reads / by_species[sp]['reads']:.4f}"))

    out_s = DATA / f"census_species_{run}.tsv"
    with open(out_s, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("species", "genes_with_reads", "unique_reads", "top_gene",
                    "top_gene_reads", "top_gene_share"))
        for sp, s in sorted(by_species.items(), key=lambda kv: -kv[1]["reads"]):
            w.writerow((sp, s["genes"], s["reads"], s["top_gene"][0], s["top_gene"][1],
                        f"{s['top_gene'][1] / s['reads']:.4f}"))

    print(f"{run}: {total_reads:,} reads, {unique_reads:,} species-unique, "
          f"{ambiguous_reads:,} ambiguous across species")
    print(f"  {len(genes):,} (species, gene) pairs carry any read, "
          f"over {len(by_species):,} species")
    print(f"  {listed:,} listed at >= {args.min_reads} reads -> {out_g.name}")
    print(f"  species summary -> {out_s.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
