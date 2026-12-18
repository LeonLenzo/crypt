#!/usr/bin/env python3
"""The census of every touched gene, tidied for one plot that separates organisms from sinks.

    python research/03_align/02_align/prep_sinks.py

Reads  data/census_genes_<run>.tsv      every (species, gene) with reads, from gene_census.py
       data/census_species_<run>.tsv    the per-species totals
       release/03_classify/.../supp_data_s5_detections.tsv   whether the screen called it
Writes data/sinks_genes.tsv             one row per drawn point
       data/sinks_species.tsv           one row per (run, species)

## THE TWO AXES, AND WHY NEITHER IS A READ COUNT

A read count cannot separate a present organism from a reference that attracts reads: the
uninoculated plant SRR14239691 carries 114,702 *P. graminis*-unique reads. The two statistics
that do separate them are both about SHAPE, and both are scale-free:

    genes_with_reads   the host in that same library spreads over 44,812 genes; every fungal
                       signal in it sits on 1 to 6.
    top_bin_share      the fraction of a gene's reads starting in the busiest of 32 bins.
                       PGT21_000609 reads 0.81 here and 99.5% of its reads cover ONE BASE.

`covered` and `span_covered` are deliberately NOT used. Both rise with read count by
construction -- 110,000 reads on a 660 bp transcript put some depth on 99.8% of its bases while
0.07% of the peak height -- and both misled this analysis before that was understood.

## THE CALL STATUS IS THE THIRD DIMENSION, AND IT IS NOT THE TRUTH

A gene is coloured by whether `03_classify` called its species in that run, because the
interesting cases are the disagreements. It is not a label of correctness: the screen misses
sub-floor organisms and the aligner's uniqueness is containment, not fit. The plot exists to
show which disagreements share a shape.
"""

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
HOST = "triticum_aestivum"


def slug(name):
    """Taxon name -> the species slug the index tags with."""
    s = name.lower().strip()
    s = re.sub(r"[^a-z0-9]+", "_", s)
    return s.strip("_")


def main():
    calls = {}
    for r in csv.DictReader(open(C.DETECTIONS, newline="", encoding="utf-8"), delimiter="\t"):
        if r.get("arm") and r["arm"] != C.ARM:
            continue
        calls[(r["run"], slug(r["taxon"]))] = r.get("coverage", "")

    gene_rows, species_rows = [], []
    runs = sorted(p.stem.replace("census_genes_", "")
                  for p in DATA.glob("census_genes_*.tsv"))
    if not runs:
        sys.exit("no census tables in data/ — run gene_census.py first")

    for run in runs:
        for r in csv.DictReader(open(DATA / f"census_genes_{run}.tsv", newline="",
                                     encoding="utf-8"), delimiter="\t"):
            sp = r["species"]
            gene_rows.append({
                "run": run, "species": sp, "gene": r["gene"],
                "reads": r["reads"], "transcript_length": r["transcript_length"],
                "top_bin_share": r["top_bin_share"], "bins_occupied": r["bins_occupied"],
                "share_of_species": r["share_of_species"],
                "kind": "host" if sp == HOST else "fungus",
                "called": "yes" if (run, sp) in calls else "no",
            })
        for r in csv.DictReader(open(DATA / f"census_species_{run}.tsv", newline="",
                                     encoding="utf-8"), delimiter="\t"):
            sp = r["species"]
            species_rows.append({
                "run": run, "species": sp,
                "genes_with_reads": r["genes_with_reads"],
                "unique_reads": r["unique_reads"],
                "top_gene": r["top_gene"], "top_gene_reads": r["top_gene_reads"],
                "top_gene_share": r["top_gene_share"],
                "kind": "host" if sp == HOST else "fungus",
                "called": "yes" if (run, sp) in calls else "no",
            })

    for name, rows in (("sinks_genes", gene_rows), ("sinks_species", species_rows)):
        out = DATA / f"{name}.tsv"
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"  {len(rows):,} rows -> {out.relative_to(C.ROOT)}")

    called = sum(1 for r in species_rows if r["called"] == "yes")
    print(f"{len(runs)} runs: {len(species_rows):,} (run, species) pairs, "
          f"{called:,} called by {C.ARM}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
