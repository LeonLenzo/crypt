#!/usr/bin/env python3
"""_common.py — the tables research/03_align reads, named once.

Everything here is produced by `release/`. **This module consumes the deliverable and never
reaches around it into another module's scratch**, which is the same contract the figures run
on: the shipped tables are the interface, so a number quoted here can be traced to a published
file rather than to an intermediate that may have moved.

Paths that cross module boundaries in the research tree live in `research/_paths.py`; these do
not cross anything, they are this module's own inputs.
"""
import os
from pathlib import Path

_MARKERS = ("CLAUDE.md", ".gitignore")


def _root(start=None):
    here = Path(start or __file__).resolve()
    for d in (here, *here.parents):
        if d.is_dir() and any((d / m).exists() for m in _MARKERS):
            return d
    raise RuntimeError(f"repo root not found above {here}")


ROOT = _root()
RELEASE = ROOT / "release"

# ── 03_classify: what was called, and in which runs ─────────────────────────────────────────
DETECTIONS = RELEASE / "03_classify/data/outputs/supp_data_s5_detections.tsv"
RUNS = RELEASE / "03_classify/data/outputs/supp_data_s6_runs.tsv"

# ── 02_reference: the taxa, the assemblies, and which assembly was already chosen ───────────
REFERENCE = RELEASE / "02_reference/data/outputs/supp_data_s3_reference.tsv"
ASSEMBLIES = RELEASE / "02_reference/data/curation/screen_assemblies.tsv"
BUILD_PLAN = RELEASE / "02_reference/data/curation/build_plan.tsv"
EXTRA_CDS = RELEASE / "02_reference/data/curation/extra_cds_db2.tsv"
HOST_CDS_MANIFEST = RELEASE / "02_reference/data/raw/host_cds_manifest.tsv"

# ── 01_cohort: the runs themselves ──────────────────────────────────────────────────────────
COHORT = RELEASE / "01_cohort/data/outputs/supp_data_s2_cohort.tsv"
READS = RELEASE / "01_cohort/raw/reads"          # one directory per BioProject, on Lustre
READS_MANIFEST = RELEASE / "01_cohort/data/raw/reads_manifest.tsv"

# CDS as 02_reference stores it. One directory per accession on scratch; the same tree is in
# the db1p library backup on Acacia, which is where it comes from if scratch has been purged.
CDS_DIR = RELEASE / "02_reference/data/raw/cds"
HOST_CDS_DIR = RELEASE / "02_reference/data/raw/host_cds"

# The host, decided 2026-11-25: Chinese Spring alone, NOT db2's 19-cultivar sink.
HOST_ENSEMBL = "triticum_aestivum_refseqv2"
HOST_ACCESSION = "GCA_018294505.1"
HOST_TAXID = "4565"

ARM = "db2"

# THE LENGTH FLOOR FOR GENE BREADTH, decided 2026-11-30, enforced in 03_assign and not here.
# Gene breadth (distinct genes carrying species-unique reads) is one of job 1's three presence
# facts, and an over-annotated reference inflates it with short spurious ORFs: A. alternata's
# rejected annotation held 5,153 records under 300 bp. Choosing a better assembly fixes that
# case and CANNOT fix P. nodorum, where all 153 annotated assemblies of the species come from
# one 2021 submission at 17,100-17,800 genes and a 933 bp median. So the floor is applied where
# it bites, uniformly, to every species alike: a transcript shorter than this does not count
# toward gene breadth. It still carries reads, and those reads still count toward species-unique
# totals; what it cannot do is add a gene to the breadth statistic.
MIN_CDS_FOR_BREADTH = 300

# Where the big artefacts go: the reference FASTA, the transcript table, the index, the BAMs.
# OUTSIDE the repo, deliberately. The repo holds code and small tables; a 1.2 GB FASTA and a
# 60 MB transcript table are neither. ALIGN_WORK overrides it, which is how a SLURM job points
# at its own scratch directory.
ALIGN_WORK = Path(os.environ.get("ALIGN_WORK", ROOT.parent / "_align"))
