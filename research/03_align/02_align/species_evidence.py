#!/usr/bin/env python3
"""The three presence facts for ONE species in ONE BAM: breadth, concentration, identity.

    python research/03_align/02_align/species_evidence.py \
        --bam $ALIGN_WORK/genus/bam_k50/PRJNA722004/SRR14239691.bam --species puccinia_graminis

Reads  the BAM, and $ALIGN_WORK/<index>/transcripts.tsv for the transcript -> gene map
Writes data/evidence_<species>_<run>.tsv   per gene: unique reads, length, covered span

A unique-read COUNT cannot tell a present organism from a reference that attracts reads, and
on 2026-12-15 that distinction became load-bearing: the uninfected-plant control carries
114,702 *P. graminis*-unique reads while `03_classify` called nothing in it at all. Either the
plant had a sub-floor rust infection or the reads are an artefact, and only the shape of the
evidence separates those.

    breadth        distinct genes carrying unique reads. A transcribing organism spreads over
                   thousands; cross-mapping concentrates on a few conserved ones.
    concentration  the share of unique reads in the top 10 genes. High means a handful of
                   sequences are doing the work.
    span           the fraction of a transcript the reads actually cover, per gene. Reads piled
                   in one window are a conserved domain pulling traffic; reads spread along the
                   CDS are expression.
    identity       the edit distance (NM) per read. A read from the organism matches closely; a
                   read from something else matches badly but still uniquely, because
                   uniqueness is about having no better home in the index, not about fitting.

**Run it on a species that IS called, in the same breath.** The numbers mean nothing in
isolation: the comparison is between a species the screen confirmed and one it did not, in
libraries of the same kind. That is why --species takes one name and the caller runs it twice.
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
TOP_N = 10


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--species", required=True, help="species slug, as in the tag")
    ap.add_argument("--index", default="genus")
    args = ap.parse_args()

    bam = Path(args.bam)
    transcripts = C.ALIGN_WORK / args.index / "transcripts.tsv"
    gene_of, length_of = {}, {}
    with open(transcripts, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["species"] and row["tag"].startswith(args.species + "|"):
                gene_of[row["tag"]] = row["gene"]
                length_of[row["tag"]] = int(row["length"])
    if not gene_of:
        sys.exit(f"no transcripts tagged {args.species} in {transcripts}")

    view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    current, hits = None, []
    per_gene = defaultdict(lambda: {"reads": 0, "starts": [], "length": 0})
    edit_distances = []
    unique_reads = 0

    def flush(records):
        nonlocal unique_reads
        species = {r[0].split("|", 1)[0] for r in records}
        if len(species) != 1 or next(iter(species)) != args.species:
            return
        unique_reads += 1
        tag, pos, nm = records[0]
        gene = gene_of.get(tag, tag)
        entry = per_gene[gene]
        entry["reads"] += 1
        entry["starts"].append(pos)
        entry["length"] = max(entry["length"], length_of.get(tag, 0))
        if nm is not None:
            edit_distances.append(nm)

    for line in view.stdout:
        fields = line.rstrip("\n").split("\t")
        name, reference, pos = fields[0], fields[2], int(fields[3])
        nm = next((int(f.split(":")[-1]) for f in fields[11:] if f.startswith("NM:i:")), None)
        if name != current:
            if current is not None:
                flush(hits)
            current, hits = name, []
        hits.append((reference, pos, nm))
    if current is not None:
        flush(hits)
    view.stdout.close()
    view.wait()

    if not unique_reads:
        print(f"{args.species} in {bam.name}: no species-unique reads")
        return 0

    ranked = sorted(per_gene.items(), key=lambda kv: -kv[1]["reads"])
    top = sum(entry["reads"] for _, entry in ranked[:TOP_N])
    spans = []
    for _, entry in per_gene.items():
        if entry["length"] and len(entry["starts"]) > 1:
            spans.append((max(entry["starts"]) - min(entry["starts"])) / entry["length"])

    print(f"{args.species} in {bam.name}")
    print(f"  species-unique reads   {unique_reads:,}")
    print(f"  genes with unique reads {len(per_gene):,} of {len(set(gene_of.values())):,} "
          f"in the reference ({len(per_gene) / max(len(set(gene_of.values())), 1):.1%})")
    print(f"  top {TOP_N} genes hold    {top / unique_reads:.1%} of unique reads")
    print(f"  median reads per gene   {statistics.median(e['reads'] for e in per_gene.values())}")
    if spans:
        print(f"  median span covered     {statistics.median(spans):.2f} of transcript length")
    if edit_distances:
        print(f"  edit distance per read  median {statistics.median(edit_distances)}, "
              f"mean {statistics.mean(edit_distances):.2f}, "
              f"zero-mismatch {sum(1 for d in edit_distances if d == 0) / len(edit_distances):.1%}")
    print("  busiest genes: " + ", ".join(f"{g}({e['reads']:,})" for g, e in ranked[:4]))

    DATA.mkdir(parents=True, exist_ok=True)
    out = DATA / f"evidence_{args.species}_{bam.stem}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("gene", "unique_reads", "transcript_length", "span_covered"))
        for gene, entry in ranked:
            span = ((max(entry["starts"]) - min(entry["starts"])) / entry["length"]
                    if entry["length"] and len(entry["starts"]) > 1 else "")
            w.writerow((gene, entry["reads"], entry["length"],
                        f"{span:.3f}" if span != "" else ""))
    print(f"  wrote {out.relative_to(C.ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
