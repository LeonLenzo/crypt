#!/usr/bin/env python3
"""Align the selected runs against the tagged reference. The BAM is the product.

    python research/03_align/02_align/align.py --label pleosporaceae --limit 3 --time-only
    python research/03_align/02_align/align.py --label pleosporaceae --shard 1:8
    python research/03_align/02_align/align.py --label pleosporaceae --run ERR4315145 --local

Reads  ../02_align/data/runs_<target>.tsv       which runs, from select_runs.py
       $ALIGN_WORK/<label>/index.*.bt2          the index, from 01_index
       release/01_cohort/raw/reads/<project>/   the fastqs, on Lustre
Writes $ALIGN_WORK/<label>/bam/<project>/<run>.bam        read-grouped, UNSORTED
       $ALIGN_WORK/<label>/bam/align_manifest_<shard>.tsv run -> rate, seconds, bytes

## NO SORT, AND THAT IS A DECISION RATHER THAN AN OMISSION

bowtie2 emits a read's alignments consecutively, so its output is already grouped by read name,
which is exactly what assignment needs: the species tags of one read's alignments have to be
seen together to decide whether the read is species-unique. A coordinate sort would destroy
that grouping and then `03_assign` would have to re-group by name anyway.

Positional evenness does not need a sorted BAM either. Where a read fell is in the record, not
in the order of records, so spread per transcript is computed from the same single pass. Sorting
~900 Gbases of alignments to recover information already present would be the most expensive
no-op in the pipeline.

## MEASURED 2026-11-30: A CLADE-SCOPED INDEX CANNOT CONFIRM PRESENCE IN A FIELD SAMPLE

The first three runs aligned against the Pleosporaceae index produced *Stemphylium
lycopersici* as the top fungal species by unique reads in all three (132,463 / 68,960 /
45,172). `db2` calls that tomato pathogen in ONE run of the entire cohort.

The reason is in the runs' own detections: they are dominated by *Puccinia triticina* and
*graminis*, *Zymoseptoria tritici* and *Microdochium nivale* at coverage 0.17 to 0.60, and not
one of those is in a Pleosporaceae index. **Reads from an organism absent from the index are
pushed onto whatever relative IS present**, which is the failure the module's own design names
as the reason the competitive reference is load-bearing. A family-scoped index makes every
other fungus in a field sample a missing organism, so its species-unique counts are an artefact
of the scope rather than evidence about an organism.

So the index has to hold every taxon the screen called, plus competitors: **genus scope, 481
taxa, ~9 Gbp**. The Pleosporaceae index remains useful for exactly one thing, which is
measuring this effect, and it was worth 13 minutes to learn it rather than arguing it.

## -k, AND THE FALSE UNIQUENESS IT CAN MANUFACTURE

`-k N` reports up to N alignments and stops looking. A read whose first N alignments all belong
to ONE species is counted species-unique, while alignment N+1 might have belonged to another:
**the cap can create uniqueness rather than only hiding ambiguity**. So N is deliberately well
above the number of species a conserved transcript plausibly matches, and `03_assign` reports
the share of reads that hit the ceiling. **MEASURED: k=20 is far too low.** On the Pleosporaceae
index 21%, 54% and 32% of aligned reads sat at the ceiling, over an index of 62 taxa; a 481-taxon
index can only be worse, so k is swept on the real index before any production run. A rising ceiling rate invalidates the uniqueness call
rather than merely weakening it, which is why it is reported beside every statistic and not
buried in a log.

MAPQ is never filtered on: in `-k` mode its meaning changes, so a MAPQ filter does something
other than what it looks like.

## END-TO-END BY DEFAULT

`--local` soft-clips, which helps against a divergent reference and lets a conserved domain
carry a read that end-to-end would reject. That trade is measured on the controls rather than
chosen on principle, so both modes exist and the mode is recorded in the manifest. The dry run
does one library both ways.

## RESUME IS A NON-EMPTY BAM IN ITS FINAL PLACE

Alignments are written to a per-shard temporary name and renamed on success. A job killed by a
timeout otherwise leaves a short, readable, wrong BAM that existence alone would mark done, the
same trap 03_classify's reports hit.
"""

import argparse
import csv
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = HERE / "data"
DEFAULT_K = 20


def rd(path):
    with open(path, newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def bowtie2_command(index, fastqs, threads, k, local, extra=()):
    cmd = ["bowtie2", "-x", str(index), "--threads", str(threads), "-k", str(k),
           "--no-unal", "--local" if local else "--end-to-end"]
    if len(fastqs) >= 2:
        cmd += ["-1", str(fastqs[0]), "-2", str(fastqs[1])]
    else:
        cmd += ["-U", str(fastqs[0])]
    return cmd + list(extra)


def align_one(row, index, out_dir, threads, k, local, tmp_tag):
    """Run bowtie2 into a BAM. Returns (seconds, bytes, alignment-rate line)."""
    project = row["BioProject"]
    reads = [C.ROOT / C.READS.relative_to(C.ROOT) / project / name
             for name in row["files"].split(";")]
    for path in reads:
        if not path.exists():
            raise FileNotFoundError(path)
    destination = out_dir / project / f"{row['run']}.bam"
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(f".{tmp_tag}.tmp.bam")

    started = time.time()
    with open(temporary, "wb") as sink:
        aligner = subprocess.Popen(
            bowtie2_command(index, reads, threads, k, local),
            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        packer = subprocess.Popen(["samtools", "view", "-b", "-@", "2", "-"],
                                  stdin=aligner.stdout, stdout=sink,
                                  stderr=subprocess.PIPE)
        aligner.stdout.close()
        pack_err = packer.communicate()[1]
        align_err = aligner.stderr.read()
        aligner.stderr.close()
        aligner.wait()
    if aligner.returncode or packer.returncode:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(f"{row['run']}: bowtie2 {aligner.returncode}, "
                           f"samtools {packer.returncode}\n"
                           f"{align_err.decode()[-2000:]}\n{pack_err.decode()[-500:]}")
    size = temporary.stat().st_size
    if not size:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(f"{row['run']}: empty BAM")
    os.replace(temporary, destination)
    summary = [line for line in align_err.decode().splitlines()
               if "overall alignment rate" in line]
    return time.time() - started, size, (summary[0].strip() if summary else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", default="pleosporaceae", help="which index to align against")
    ap.add_argument("--target", default="alternaria_clusters", help="which run list")
    ap.add_argument("--shard", default="1:1", metavar="I:N",
                    help="process shard I of N, so one job per shard")
    ap.add_argument("--run", action="append", help="align only these runs")
    ap.add_argument("--limit", type=int, help="stop after this many runs")
    ap.add_argument("--threads", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
    ap.add_argument("-k", type=int, default=DEFAULT_K, help=f"alignments per read "
                    f"(default {DEFAULT_K}); see the docstring on false uniqueness")
    ap.add_argument("--local", action="store_true", help="soft-clipping mode, for the "
                                                         "end-to-end comparison")
    ap.add_argument("--tag", default="", help="suffix for the output directory, so a "
                    "parameter sweep does not collide with the production BAMs")
    ap.add_argument("--time-only", action="store_true",
                    help="align, report throughput, and KEEP the BAMs; the sizing run")
    args = ap.parse_args()

    index = C.ALIGN_WORK / args.label / "index"
    if not Path(f"{index}.1.bt2").exists() and not Path(f"{index}.1.bt2l").exists():
        sys.exit(f"no bowtie2 index at {index}.*; run 01_index first")

    rows = list(rd(RUNS / f"runs_{args.target}.tsv"))
    if args.run:
        wanted = set(args.run)
        rows = [r for r in rows if r["run"] in wanted]
    index_of, shards = (int(part) for part in args.shard.split(":"))
    rows = [r for i, r in enumerate(rows) if i % shards == index_of - 1]
    if args.limit:
        rows = rows[:args.limit]
    if not rows:
        sys.exit("no runs selected")

    out_dir = C.ALIGN_WORK / args.label / (f"bam_{args.tag}" if args.tag else "bam")
    tmp_tag = f"s{index_of}of{shards}"
    manifest_path = out_dir / f"align_manifest_{tmp_tag}.tsv"
    out_dir.mkdir(parents=True, exist_ok=True)
    fresh = not manifest_path.exists()
    manifest = open(manifest_path, "a", newline="", encoding="utf-8")
    writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
    if fresh:
        writer.writerow(("run", "BioProject", "mode", "k", "bases", "seconds",
                         "bam_bytes", "gbases_per_hour", "alignment_rate"))

    done = skipped = 0
    total_bases = total_seconds = 0
    for row in rows:
        destination = out_dir / row["BioProject"] / f"{row['run']}.bam"
        if destination.exists() and destination.stat().st_size:
            skipped += 1
            continue
        try:
            seconds, size, rate = align_one(row, index, out_dir, args.threads,
                                            args.k, args.local, tmp_tag)
        except Exception as problem:                                  # noqa: BLE001
            print(f"  FAILED {row['run']}: {problem}", flush=True)
            continue
        bases = int(row["bases"]) if row["bases"].isdigit() else 0
        throughput = (bases / 1e9) / (seconds / 3600) if seconds else 0
        writer.writerow((row["run"], row["BioProject"], "local" if args.local else "end-to-end",
                         args.k, bases, f"{seconds:.0f}", size, f"{throughput:.2f}", rate))
        manifest.flush()
        done += 1
        total_bases += bases
        total_seconds += seconds
        print(f"  {row['run']}  {bases / 1e9:5.2f} Gb  {seconds / 60:6.1f} min  "
              f"{size / 1e9:5.2f} GB bam  {rate}", flush=True)
    manifest.close()

    print(f"shard {args.shard}: {done} aligned, {skipped} already present")
    if done:
        rate = (total_bases / 1e9) / (total_seconds / 3600)
        print(f"  {total_bases / 1e9:.1f} Gbases in {total_seconds / 3600:.2f} h "
              f"= {rate:.2f} Gbases/h on {args.threads} threads")
        remaining = sum(int(r["bases"]) for r in rd(RUNS / f"runs_{args.target}.tsv")
                        if r["bases"].isdigit()) / 1e9
        print(f"  the whole target is {remaining:.0f} Gbases: "
              f"{remaining / rate:.1f} job-hours at this rate, "
              f"{remaining / rate / 8:.1f} h across 8 shards")
    return 0


if __name__ == "__main__":
    sys.exit(main())
