#!/usr/bin/env python3
"""Choose the runs job 1 aligns, and say why in the same file.

    python research/03_align/02_align/select_runs.py --target alternaria_clusters
    python research/03_align/02_align/select_runs.py --target tier_a

Reads  release/03_classify/data/outputs/supp_data_s5_detections.tsv   the db2 calls
       release/01_cohort/data/outputs/supp_data_s2_cohort.tsv         depth and layout
       release/01_cohort/data/raw/reads_manifest.tsv                  what is on disk
Writes data/runs_<target>.tsv   run, BioProject, why, bases, layout, files

The selection is a FILE rather than a flag so that it can be audited and re-run: a run list
derived inside the aligner would be invisible the moment the thresholds moved.

## THE TARGETS

`ladder` is the four control-ladder runs the detection-space panels draw, for the method
supplements. The other two are 03_classify's two open questions.

`alternaria_clusters`: runs where three or more *Alternaria* species were called. The genus is
the one that calls fourteen congeners within a few percent of each other, and the classifier
cannot tell one organism from twenty because the genus' k-mer space is shared by construction.

`tier_a`: runs carrying a call in a genus where a wheat pathogen sits in the reference with no
NCBI gene model, so `db2` could remove a false call without being able to make the true one.
*A. triticina* against *S. lycopersici* is the case.

A run with no reads on disk is reported and excluded rather than silently dropped: the
denominator of an alignment job has to be auditable.
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data"
MIN_CLUSTER = 3
CLUSTER_GENUS = "Alternaria"
TIER_A_GENERA = ("Alternaria", "Stemphylium")


def rd(path):
    """Read a TSV, skipping the authored `#` comment block some input tables carry."""
    with open(path, newline="", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    yield from csv.DictReader(lines, delimiter="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--target", choices=("alternaria_clusters", "tier_a", "ladder"),
                    default="alternaria_clusters")
    args = ap.parse_args()

    by_run = defaultdict(lambda: defaultdict(list))
    for r in rd(C.DETECTIONS):
        if r["arm"] == C.ARM and r["taxon_class"] != "host":
            by_run[r["run"]][r["genus"]].append(r)

    if args.target == "ladder":
        # The control ladder the detection-space panels draw, read from the SAME authored file
        # (03_classify/data/inputs/panel_runs.tsv) rather than re-chosen here. The method
        # supplements then use the same four exemplars as the main figures, which is what lets
        # a reader carry an intuition from one to the other, and it spans a spore library to an
        # uninfected plant rather than resting on one field sample.
        selected = {}
        for r in rd(C.RELEASE / "03_classify/data/inputs/panel_runs.tsv"):
            selected[r["run"]] = f"rung {r['rung']}: {r['label']}"
    elif args.target == "alternaria_clusters":
        selected = {run: f"{len(g[CLUSTER_GENUS])} {CLUSTER_GENUS} species called"
                    for run, g in by_run.items()
                    if len(g.get(CLUSTER_GENUS, [])) >= MIN_CLUSTER}
    else:
        selected = {}
        for run, g in by_run.items():
            hits = [t for genus in TIER_A_GENERA for t in g.get(genus, [])]
            if hits:
                selected[run] = "; ".join(sorted({f"{t['taxon']}" for t in hits}))

    cohort = {r["run"]: r for r in rd(C.COHORT)}
    manifest = {r["run"]: r for r in rd(C.READS_MANIFEST)}

    rows, missing = [], []
    for run, why in sorted(selected.items()):
        entry = manifest.get(run)
        if not entry or entry["status"] != "present":
            missing.append(run)
            continue
        meta = cohort.get(run, {})
        rows.append({"run": run, "BioProject": entry["BioProject"], "why": why,
                     "bases": meta.get("base_count", ""),
                     "layout": meta.get("library_layout", ""),
                     "files": entry["files"]})

    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"runs_{args.target}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    total = sum(int(r["bases"]) for r in rows if r["bases"].isdigit())
    layouts = defaultdict(int)
    for r in rows:
        layouts[r["layout"] or "unknown"] += 1
    print(f"target {args.target}: {len(rows)} runs, {total / 1e9:.1f} Gbases")
    print(f"  layout: {dict(layouts)}")
    print(f"  projects: {len({r['BioProject'] for r in rows})}")
    if missing:
        print(f"  EXCLUDED, no reads on disk: {len(missing)} ({', '.join(missing[:5])})")
    print(f"  wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
