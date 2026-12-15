#!/usr/bin/env python3
"""Which predicted CDS files `extra_cds_db2.tsv` names but the filesystem no longer has.

    python research/predict/missing_cds.py
    python research/predict/missing_cds.py --write

Reads  release/02_reference/data/curation/extra_cds_db2.tsv   the 135, tracked
       the paths it names, on scratch
Writes data/missing_cds.tsv   accession-first, the format fetch and predict read

Written 2026-12-02 after the scratch purge took **64 of the 135** predicted CDS files while
leaving `extra_cds_db2.tsv` naming all of them. The table is tracked and the sequence is not,
so the recipe survived and the ingredients did not, and nothing in the pipeline noticed:
`build_db.py` would have failed at build time, months later, on a database nobody was
rebuilding.

**Presence is a non-empty file, never a directory.** The purge removes files and leaves the
directories, so a directory check counts an empty skeleton as held. `fetch_genomes.py` already
says this in its own docstring; this script is the same rule applied one stage later, to the
output rather than the input.

The predicted CDS is the only input in the whole reference chain that cannot be re-downloaded:
NCBI has the assemblies and Ensembl has the host, but these gene models were made here. That is
what makes this audit worth a script rather than a one-off command.
"""

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
_MARKERS = ("CLAUDE.md", ".gitignore")


def repo_root():
    for d in (HERE, *HERE.parents):
        if any((d / m).exists() for m in _MARKERS):
            return d
    raise RuntimeError("repo root not found")


ROOT = repo_root()
SOURCE = ROOT / "release/02_reference/data/curation/extra_cds_db2.tsv"
OUT = HERE / "data" / "missing_cds.tsv"
MIN_BYTES = 1000          # a coding.fa below this is a stub, not a gene set


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="write data/missing_cds.tsv")
    args = ap.parse_args()

    with open(SOURCE, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    missing, stub, present = [], [], []
    for row in rows:
        path = ROOT / row["path"]
        if not path.exists():
            missing.append(row)
        elif path.stat().st_size < MIN_BYTES:
            stub.append(row)
        else:
            present.append(row)

    print(f"{len(rows)} predicted CDS named by extra_cds_db2.tsv")
    print(f"  present   {len(present)}")
    print(f"  missing   {len(missing)}")
    print(f"  stub (<{MIN_BYTES} bytes, counts as missing) {len(stub)}")
    gone = missing + stub
    if gone:
        tiers = {}
        for row in gone:
            tiers[row["tier"]] = tiers.get(row["tier"], 0) + 1
        print(f"  by worklist tier: {tiers}")

    if args.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        with open(OUT, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(("accession", "taxid", "tier", "reason"))
            for row in sorted(gone, key=lambda r: r["accession"]):
                w.writerow((row["accession"], row["taxid"], row["tier"], row["reason"]))
        print(f"  wrote {OUT.relative_to(ROOT)} with {len(gone)} rows")
        print(f"  fetch:   LIST=data/missing_cds.tsv sbatch --array=1-{len(gone)}%20 "
              f"research/predict/fetch125.slurm")
        print(f"  predict: LIST=data/missing_cds.tsv sbatch --array=1-{len(gone)}%24 "
              f"research/predict/predict125.slurm")
    return 0


if __name__ == "__main__":
    sys.exit(main())
