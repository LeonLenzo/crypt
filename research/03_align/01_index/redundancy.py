#!/usr/bin/env python3
"""Measure within-species transcript redundancy, so the sequence decides what metadata cannot.

    python research/03_align/01_index/redundancy.py --label pleosporaceae
    python research/03_align/01_index/redundancy.py --cds GCA_016097525.1 GCA_001642055.1

Reads  data/index_plan_<label>.tsv   the picks, or --cds for a head-to-head on accessions
       the CDS files themselves
Writes data/redundancy_<label>.tsv   one row per assembly measured (small, tracked)

`plan_index.py` FLAGS a pick whose gene count disagrees with its species and refuses to decide
why, because the metadata cannot: a doubled gene count is a hybrid, a duplicated annotation, or
a genuinely larger genome, and NCBI's table says the same thing in all three cases. **This is
the measurement that separates them.** A duplicated annotation carries a near-identical twin
for most of its loci; a larger genome carries more DISTINCT genes.

## THE VERDICT IS RELATIVE TO THE CLADE, measured 2026-11-30

The first version used absolute thresholds, calibrated on the Pleosporaceae plan where every
pick sat between 1,059 and 1,347 bp. **They do not transfer, and the genus-scope run proved
it.** Order medians over the 481 measured assemblies:

    Hypocreales      146   1236 bp    3.0% short   0.000 duplicated
    Eurotiales       102   1200 bp    4.8%         0.002
    Pleosporales      78   1208 bp    3.3%         0.000
    Ustilaginales     11   1434 bp    2.6%         0.021
    Pucciniales        7    858 bp   10.0%         0.051

**Pucciniales is a different organism, not a worse annotation.** Rust CDS medians are genuinely
shorter, rust short-ORF shares genuinely higher, and a dikaryon's two haplotypes genuinely
duplicate loci. Absolute thresholds flagged *P. graminis*, *P. sorghi* and *P. coronata* for
being rusts, while all three sit at 0.84 to 0.91 of their OWN order's median.

So each assembly is judged against the other measured assemblies of its order, leave-one-out,
falling back to its class and then to absolute values when the order holds too few to calibrate
with. What survives that correction is the set worth acting on: *P. nodorum* at 933 bp with
15.8% short against its order's 1,208 bp and 3.3%, and *P. lingam* at 1,002 bp with 17.7%.
*P. coronata*'s 0.314 duplication survives too, which is what a phased dikaryon looks like and
is still a reason not to count both haplotypes as distinct genes.

## TWO STATISTICS, BECAUSE THE FIRST ONE ANSWERED NO AND THE QUESTION WAS STILL OPEN

**`duplicated`**: for each transcript, sample every 16th 31-mer, then ask whether another
transcript of the same assembly shares at least 90% of that sample. The share of transcripts
for which one does.

**`median_length` and `short_share`**: the median CDS length, and the share of CDS under 300 bp.

The second pair exists because the first answered the *A. alternata* question with a flat no and
the assembly was still wrong, measured 2026-11-26. `GCA_016097525.1` declares 24,347 genes
against the species median of 11,928, and `duplicated` is **0.002**: it carries no duplicated
loci at all. What it carries is an OVER-ANNOTATION. Its median CDS is 576 bp with 21.2% under
300 bp, against 1,149 bp and 3.9% for `GCA_001642055.1`, and the two hold 21.1 and 18.5 Mbp of
coding sequence. Same genome, same coding content, nearly twice as many records, each about
half as long. Every other pick in the Pleosporaceae plan sits between 1,059 and 1,347 bp.

**That distinction decides a presence fact.** Gene breadth, the count of distinct genes carrying
species-unique reads, is one of the three things job 1 reads, and 5,153 sub-300 bp ORFs inflate
it while adding exactly the short targets cross-mapping concentrates on. So the length
distribution is not a tidiness check; it is the statistic that protects the measurement.

`duplicated` stays, as a null result worth having: over the 62 Pleosporaceae picks its median is
0.000 and its maximum 0.104 (*Stemphylium vesicarium*), which is gene families rather than
duplication. Locus duplication is not a problem in this index, and now that is known rather
than assumed.

Sampling rather than every k-mer because the answer does not need the precision and the cost is
16x: a 13,000-transcript assembly reduces to about a million hashes. **It is a redundancy
measure and not an identity measure.** Two transcripts sharing 90% of sampled k-mers are
near-duplicates at nucleotide level, which is what matters for an index, but the number is not
a percent identity and should not be quoted as one.

A real gene family raises this a little and a duplicated assembly raises it a lot, so the run
prints the whole plan's distribution rather than a threshold: the comparison is between
assemblies of the SAME species, where the only difference is the annotation.
"""

import argparse
import csv
import gzip
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _common as C  # noqa: E402

HERE = Path(__file__).resolve().parent
PLANS = HERE / "data"
K = 31
# Clade-relative multipliers, and the absolute values they fall back to when a clade is too
# small to calibrate with. The multipliers are what the thresholds actually are; the absolutes
# only apply to an assembly whose order and class hold fewer than MIN_CLADE_PEERS measured
# relatives, where there is nothing to be relative to.
LENGTH_RATIO = 0.70              # median CDS below this share of the clade median
SHORT_RATIO = 3.0                # short-ORF share above this multiple of the clade median
DUPLICATED_RATIO = 5.0           # duplication above this multiple of the clade median
SHORT_FLOOR = 0.08               # ... and never flagged below this absolute share
DUPLICATED_FLOOR = 0.10          # ... or this absolute duplication

# FLAG AND SUBSTITUTE ARE DIFFERENT DECISIONS, separated 2026-11-30. The thresholds above mark
# an assembly as unusual for its clade; the ones below mark it as unusable, and only those move
# a pick. The gap exists because the downstream statistics now absorb the mild cases: gene
# breadth counts only transcripts of 300 bp or more, so an annotation at 0.112 short against its
# order's 0.033 costs nothing it can act on. Substituting on a 1.04x exceedance of a floor
# (S. vesicarium at 0.104 duplication against a 0.10 floor) is churn dressed as rigour.
GROSS_LENGTH_RATIO = 0.60
GROSS_SHORT_RATIO = 4.0
GROSS_SHORT_FLOOR = 0.12
GROSS_DUPLICATED = 0.25          # absolute: a quarter of loci duplicated is a phased dikaryon
                                 # or a doubled annotation, and breadth cannot survive either
MIN_CLADE_PEERS = 4              # measured relatives needed before a clade sets a threshold
MIN_MEDIAN_CDS = 800             # the absolute fallbacks, from the Pleosporaceae calibration
MAX_SHORT_SHARE = 0.15
MAX_DUPLICATED = 0.30
STRIDE = 16
SHARE = 0.90
SHORT_CDS = 300                  # bp; below this a CDS is a short ORF, and an over-annotation
                                 # is mostly these. Not a quality judgement on one gene.
KRAKEN_PREFIX = re.compile(r"^kraken:taxid\|\d+\|")


def rd(path):
    with open(path, newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    name, chunks = None, []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name = KRAKEN_PREFIX.sub("", line[1:].split(None, 1)[0])
                chunks = []
            else:
                chunks.append(line.strip())
    if name:
        yield name, "".join(chunks)


def sampled_kmers(sequence):
    up = sequence.upper()
    return {hash(up[i:i + K]) for i in range(0, max(len(up) - K + 1, 0), STRIDE)}


def measure(path):
    """(n, median length, duplicated fraction, worst partner count, short share, coding bp)."""
    kmers, lengths = {}, []
    for name, sequence in records(path):
        if len(sequence) < K:
            continue
        kmers[name] = sampled_kmers(sequence)
        lengths.append(len(sequence))
    index = defaultdict(list)
    for name, ks in kmers.items():
        for k in ks:
            index[k].append(name)
    duplicated = 0
    partners = []
    for name, ks in kmers.items():
        if not ks:
            continue
        shared = defaultdict(int)
        for k in ks:
            for other in index[k]:
                if other != name:
                    shared[other] += 1
        hits = [o for o, n in shared.items() if n >= SHARE * len(ks)]
        if hits:
            duplicated += 1
        partners.append(len(hits))
    n = len(kmers)
    short = sum(1 for length in lengths if length < SHORT_CDS) / len(lengths) if lengths else 0.0
    return (n, int(statistics.median(lengths)) if lengths else 0,
            duplicated / n if n else 0.0, max(partners) if partners else 0,
            short, sum(lengths))


def cds_path(accession):
    for candidate in (C.CDS_DIR / accession / "cds_from_genomic.fna",
                      C.ROOT / "research/predict/data/predicted" / accession / "coding.fa"):
        if candidate.exists():
            return candidate
    sys.exit(f"no CDS on this machine for {accession}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", default="pleosporaceae", help="measure every pick in this plan")
    ap.add_argument("--cds", nargs="+", metavar="ACCESSION",
                    help="measure these accessions instead, for a head-to-head")
    ap.add_argument("--flagged-only", action="store_true",
                    help="measure only the picks plan_index.py flagged, and their runners-up")
    ap.add_argument("--new-only", action="store_true",
                    help="measure only picks absent from the existing table and merge them in, "
                         "which is the loop step after a substitution")
    ap.add_argument("--reclassify", action="store_true",
                    help="recompute the verdicts from an existing table, measuring nothing. "
                         "The thresholds will be tuned more than once and the measurements "
                         "will not change when they are")
    args = ap.parse_args()

    reference = list(rd(C.REFERENCE))
    lineage = {r["ncbi_taxid"]: (r["order"], r["class"]) for r in reference}
    lineage_by_name = {r["taxon"]: (r["order"], r["class"]) for r in reference}

    targets = []
    if args.cds:
        targets = [(a, a, "", "") for a in args.cds]
    else:
        with open(PLANS / f"index_plan_{args.label}.tsv", newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["role"] == "host":
                    continue
                accession = row["accession"] or Path(row["cds_path"]).parent.name
                if args.flagged_only and not row["flags"]:
                    continue
                targets.append((accession, row["taxon"], row["flags"], row["taxid"]))
                if args.flagged_only:
                    for other in filter(None, row["runners_up"].split(";")):
                        targets.append((other.split("(")[0], row["taxon"] + " (runner-up)",
                                        "", row["taxid"]))

    # PASS 1: measure. Nothing is judged yet, because the thresholds come out of this set.
    rows = []
    if args.new_only:
        existing = PLANS / f"redundancy_{args.label}.tsv"
        known = {}
        if existing.exists():
            for r in rd(existing):
                r["median_length"] = int(r["median_length"])
                r["transcripts"] = int(r["transcripts"])
                known[r["accession"]] = r
        fresh = [x for x in targets if x[0] not in known]
        print(f"{len(known)} already measured, {len(fresh)} new")
        rows = [dict(r) for r in known.values()]
        for r in rows:
            for key in ("basis", "clade", "clade_n", "clade_median_length",
                        "clade_median_short", "clade_median_duplicated", "verdict", "action"):
                r.pop(key, None)
            if not r.get("order"):
                r["order"], r["class"] = lineage_by_name.get(
                    r["taxon"].replace(" (runner-up)", ""), ("", ""))
        targets = fresh
    if args.reclassify:
        existing = PLANS / f"redundancy_{args.label}.tsv"
        if not existing.exists():
            sys.exit(f"nothing to reclassify at {existing}")
        for r in rd(existing):
            r["median_length"] = int(r["median_length"])
            r["transcripts"] = int(r["transcripts"])
            for key in ("basis", "clade", "clade_n", "clade_median_length",
                        "clade_median_short", "clade_median_duplicated", "verdict", "action"):
                r.pop(key, None)
            # A table written before the lineage columns existed still reclassifies: the clade
            # comes from the reference table, which is where it came from in the first place.
            if not r.get("order"):
                r["order"], r["class"] = lineage_by_name.get(
                    r["taxon"].replace(" (runner-up)", ""), ("", ""))
            rows.append(r)
        print(f"reclassifying {len(rows)} stored measurements, reading no sequence")
        targets = []
    for accession, taxon, flags, taxid in targets:
        n, median_len, duplicated, worst, short, coding = measure(cds_path(accession))
        order, klass = lineage.get(taxid, ("", ""))
        rows.append({"accession": accession, "taxon": taxon, "flags": flags,
                     "order": order, "class": klass,
                     "transcripts": n, "median_length": median_len,
                     "short_share": f"{short:.3f}", "coding_mbp": f"{coding / 1e6:.1f}",
                     "duplicated": f"{duplicated:.3f}", "max_partners": worst})
        print(f"  measured {taxon:<32} {accession:<18} {n:>7,} tx  "
              f"median {median_len:>5} bp  short {short:>5.1%}  dup {duplicated:.3f}")

    # PASS 2: judge, against the assembly's own clade and leaving itself out of it.
    for rank_name in ("order", "class"):
        groups = defaultdict(list)
        for r in rows:
            if r[rank_name]:
                groups[r[rank_name]].append(r)
        for r in rows:
            if r.get("basis"):
                continue
            peers = [p for p in groups.get(r[rank_name], []) if p is not r]
            if len(peers) >= MIN_CLADE_PEERS:
                r["basis"] = rank_name
                r["clade"] = r[rank_name]
                r["clade_n"] = len(peers)
                r["clade_median_length"] = int(statistics.median(
                    p["median_length"] for p in peers))
                r["clade_median_short"] = statistics.median(
                    float(p["short_share"]) for p in peers)
                r["clade_median_duplicated"] = statistics.median(
                    float(p["duplicated"]) for p in peers)
    for r in rows:
        if not r.get("basis"):
            r.update(basis="absolute", clade=r["order"] or r["class"] or "", clade_n=0,
                     clade_median_length=int(MIN_MEDIAN_CDS / LENGTH_RATIO),
                     clade_median_short=MAX_SHORT_SHARE / SHORT_RATIO,
                     clade_median_duplicated=MAX_DUPLICATED / DUPLICATED_RATIO)
        length_floor = r["clade_median_length"] * LENGTH_RATIO
        short_ceiling = max(SHORT_FLOOR, r["clade_median_short"] * SHORT_RATIO)
        dup_ceiling = max(DUPLICATED_FLOOR, r["clade_median_duplicated"] * DUPLICATED_RATIO)
        r["verdict"] = ";".join(v for v, on in (
            ("over_annotated", bool(r["median_length"] and
                                    r["median_length"] < length_floor)),
            ("short_orf_heavy", float(r["short_share"]) > short_ceiling),
            ("duplicated_loci", float(r["duplicated"]) > dup_ceiling)) if on) or "ok"
        gross = any((
            r["median_length"] and
            r["median_length"] < r["clade_median_length"] * GROSS_LENGTH_RATIO,
            float(r["short_share"]) > max(GROSS_SHORT_FLOOR,
                                          r["clade_median_short"] * GROSS_SHORT_RATIO),
            float(r["duplicated"]) > GROSS_DUPLICATED))
        r["action"] = "substitute" if gross else ("flag" if r["verdict"] != "ok" else "")
        r["clade_median_short"] = f"{r['clade_median_short']:.3f}"
        r["clade_median_duplicated"] = f"{r['clade_median_duplicated']:.3f}"

    if not args.cds:
        out = PLANS / f"redundancy_{args.label}.tsv"
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        values = sorted(float(r["duplicated"]) for r in rows)
        lengths = sorted(r["median_length"] for r in rows)
        failing = [r for r in rows if r["verdict"] != "ok"]
        print(f"\n{len(rows)} assemblies measured")
        print(f"  duplicated fraction: median {statistics.median(values):.3f}, "
              f"range {values[0]:.3f} to {values[-1]:.3f}")
        print(f"  median CDS length:   median {statistics.median(lengths):.0f} bp, "
              f"range {lengths[0]} to {lengths[-1]}")
        print("\n  the clades the verdicts are relative to:")
        seen = {}
        for r in rows:
            seen.setdefault((r["basis"], r["clade"]),
                            (r["clade_n"], r["clade_median_length"],
                             r["clade_median_short"], r["clade_median_duplicated"]))
        for (basis, clade), (n, length, short, dup) in sorted(
                seen.items(), key=lambda kv: -kv[1][0]):
            if basis == "absolute":
                print(f"      {'(absolute fallback)':<24} no clade with "
                      f"{MIN_CLADE_PEERS}+ measured relatives")
            else:
                print(f"      {clade:<24} {basis:<6} n={n:<4} {length} bp  "
                      f"short {short}  dup {dup}")
        if failing:
            for action, heading in (("substitute", "UNUSABLE, the pick moves"),
                                    ("flag", "unusual for its clade, flagged only")):
                group = [r for r in failing if r["action"] == action]
                if not group:
                    continue
                print(f"\n  {len(group)} {heading}:")
                for r in group:
                    print(f"      {r['taxon']} {r['accession']}: {r['verdict']} "
                          f"({r['median_length']} bp against {r['clade_median_length']}, "
                          f"{r['short_share']} short, {r['duplicated']} duplicated)")
        else:
            print("  every pick passes the sequence gate")
        print(f"wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
