#!/usr/bin/env python3
"""freshen_tree.py - hold a NON-READS tree out of the /scratch 21-day purge, and prove it.

    python tools/freshen_tree.py --tracked                      # every git-tracked file
    python tools/freshen_tree.py release/02_reference/data/db    # the index
    python tools/freshen_tree.py --tracked release/02_reference/data/db --report

The reads have `release/01_cohort/scripts/freshen_reads.py`, which is keyed on runs and
checks coverage against the cohort. NOTHING ELSE WAS PROTECTED, and the bill arrived twice:
on 2026-12-15 the purge had taken 1,110 tracked working-tree files, db2 entirely and 64
predicted CDS, and on 2026-12-17, mid-rebuild, another 42 tracked files including
`thresholds.tsv`, both `db_inspect` tables and `detect.slurm` -- which is how a queued job
failed with "Unable to open file".

MECHANISM, TAKEN FROM THE SCRIPT THAT ALREADY PROVED IT: os.utime, not a read. Reading a file
does NOT reliably move atime here at scale -- a job that read 2,950 files reported success
while 2,596 of them kept their old atime, because the client coalesces updates it is not
forced to flush. os.utime is a metadata write to the MDS, so there is nothing to coalesce.

AND IT VERIFIES. Every file is re-stat'd after writing and a file whose atime did not move is
counted as a failure, because both of this project's keep-alive bugs were silent successes.
"""

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

PURGE_DAYS = 21
HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def tracked_files():
    r = subprocess.run(["git", "-C", str(REPO), "ls-files", "-z"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"git ls-files failed: {r.stderr.strip()}")
    return [REPO / p for p in r.stdout.split("\0") if p]


def collect(paths, tracked):
    out = []
    if tracked:
        out.extend(tracked_files())
    for p in paths:
        root = Path(p)
        if not root.is_absolute():
            root = REPO / root
        if root.is_file():
            out.append(root)
        elif root.is_dir():
            out.extend(f for f in root.rglob("*") if f.is_file())
        else:
            print(f"  note: {root} does not exist, skipped")
    seen, uniq = set(), []
    for f in out:
        if f not in seen:
            seen.add(f)
            uniq.append(f)
    return uniq


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="*", help="files or directories, repo-relative or absolute")
    ap.add_argument("--tracked", action="store_true", help="include every git-tracked file")
    ap.add_argument("--report", action="store_true", help="measure atime, change nothing")
    args = ap.parse_args()
    if not args.paths and not args.tracked:
        sys.exit("nothing to freshen: pass paths, --tracked, or both")

    files = collect(args.paths, args.tracked)
    if not files:
        sys.exit("no files found. Run this on Setonix, not locally.")

    now = time.time()
    at_risk, missing = 0, 0
    oldest = 0.0
    for f in files:
        try:
            age = (now - f.stat().st_atime) / 86400
        except OSError:
            missing += 1
            continue
        oldest = max(oldest, age)
        if age > PURGE_DAYS - 7:
            at_risk += 1
    print(f"{len(files):,} files, oldest atime {oldest:.1f} days, "
          f"{at_risk:,} within a week of the {PURGE_DAYS}-day purge"
          + (f", {missing:,} unreadable" if missing else ""))
    if args.report:
        return 0

    touched, failed = 0, []
    for f in files:
        try:
            os.utime(f, (now, f.stat().st_mtime))
            touched += 1
        except OSError as e:
            failed.append((f, str(e)))

    # RE-STAT, because a keep-alive that cannot prove it kept anything alive is the bug.
    stale = []
    for f in files:
        try:
            if (time.time() - f.stat().st_atime) / 86400 > 1:
                stale.append(f)
        except OSError as e:
            failed.append((f, str(e)))
    print(f"touched {touched:,}, atime verified on {len(files) - len(stale) - len(failed):,}")
    if stale:
        print(f"  {len(stale):,} atimes did NOT move, e.g. {stale[0]}")
    for f, e in failed[:5]:
        print(f"  FAILED {f}: {e}")
    if stale or failed:
        return 1
    print("verified: every file's atime is now today's")
    return 0


if __name__ == "__main__":
    sys.exit(main())
