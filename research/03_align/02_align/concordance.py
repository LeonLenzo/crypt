#!/usr/bin/env python3
"""Do the alignments agree with the screen? One row per run and species, both sides shown.

    python research/03_align/02_align/concordance.py --tag bam_k50
    python research/03_align/02_align/concordance.py --tag bam_k50 --min-unique 1000

Reads  data/composition_genus_<tag>_<run>.tsv        species-unique reads per run
       release/03_classify/data/outputs/supp_data_s5_detections.tsv   the db2 calls
Writes data/concordance_<tag>.tsv   run x species: called, coverage, unique reads, verdict

**This is the question the module exists to answer and it cuts both ways.** 03_classify says an
organism's DNA is present above three floors, read off shared k-mer space. Alignment says reads
map to that species and to no other in the index. Agreement is evidence both are measuring the
organism; disagreement is informative in whichever direction it falls:

    confirmed    called, and carries species-unique reads
    unsupported  called, but almost no unique reads. Either the call rested on k-mer space
                 shared with a congener, or the organism is present at a depth alignment
                 cannot resolve. The coverage and the unique count together say which.
    unreported   not called, but carries unique reads. The screen's floors are deliberately
                 conservative, so this is expected at the margin and is NOT a failure; it
                 becomes interesting only when the read count is large.

**The asymmetry is deliberate.** A call with no unique reads is a problem for the call. Unique
reads with no call is a problem only for the floors, which exist to be conservative. Reading the
second as an error would turn a designed-in margin into a defect.

`--min-unique` is the only threshold and it is stated rather than tuned: the default of 1,000
reads is about what a 12,000-gene transcriptome needs before gene breadth means anything, and
the table carries the raw counts so any reader can move it.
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


def rd(path):
    with open(path, newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def slug(name):
    import re
    return re.sub(r"_+", "_", re.sub(r"[^0-9a-z]+", "_", name.lower())).strip("_")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tag", default="bam_k50", help="which alignment tag to read")
    ap.add_argument("--index", default="genus")
    ap.add_argument("--min-unique", type=int, default=1000,
                    help="species-unique reads below which alignment says nothing (default 1000)")
    args = ap.parse_args()

    tables = sorted(DATA.glob(f"composition_{args.index}_{args.tag}_*.tsv"))
    if not tables:
        sys.exit(f"no composition tables for {args.index}/{args.tag} in {DATA}")

    unique = defaultdict(dict)
    for table in tables:
        for row in rd(table):
            unique[row["run"]][row["species"]] = int(row["unique"])

    # The host is in BOTH tables and belongs in neither comparison: 03_classify ranks it rather
    # than calling it against the abundance floors, so scoring it as "unreported" would say the
    # screen missed the plant in a wheat library. It is dropped from both sides, not one, which
    # the first version got wrong: filtering only the called side made T. aestivum the largest
    # unreported species in every run.
    host = slug("Triticum aestivum")
    for run in unique:
        unique[run].pop(host, None)
    called = defaultdict(dict)
    for row in rd(C.DETECTIONS):
        if row["arm"] == C.ARM and row["run"] in unique and row["taxon_class"] != "host":
            called[row["run"]][slug(row["taxon"])] = row

    rows = []
    for run in sorted(unique):
        species = set(unique[run]) | set(called[run])
        for name in sorted(species):
            n = unique[run].get(name, 0)
            call = called[run].get(name)
            if call and n >= args.min_unique:
                verdict = "confirmed"
            elif call:
                verdict = "unsupported"
            elif n >= args.min_unique:
                verdict = "unreported"
            else:
                continue
            rows.append({"run": run, "species": name,
                         "called": "yes" if call else "no",
                         "coverage": call["coverage"] if call else "",
                         "taxon_class": call["taxon_class"] if call else "",
                         "unique_reads": n, "verdict": verdict})

    out = DATA / f"concordance_{args.tag}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    for run in sorted(unique):
        mine = [r for r in rows if r["run"] == run]
        tally = defaultdict(int)
        for r in mine:
            tally[r["verdict"]] += 1
        n_called = len(called[run])
        confirmed = tally["confirmed"]
        print(f"{run}: {n_called} db2 calls, "
              f"{confirmed} confirmed ({confirmed / max(n_called, 1):.0%}), "
              f"{tally['unsupported']} unsupported, {tally['unreported']} unreported")
        for r in sorted(mine, key=lambda r: -r["unique_reads"])[:4]:
            print(f"      {r['species']:<32} {r['unique_reads']:>10,} unique  "
                  f"cov {r['coverage'] or '-':<6} {r['verdict']}")
    print(f"\nwrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
