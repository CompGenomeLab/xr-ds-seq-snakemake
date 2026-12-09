"""
Runs the whole workflow with conda environments on the samples of
config.yaml and a 5 Mb slice of hg38, then checks the results.

    pytest .tests/integration

Environment variables:

    XRDS_TEST_CORES     cores for Snakemake (default 4)
    XRDS_CONDA_PREFIX   where conda environments are created and reused
                        (default .snakemake/conda of the repository)
    XRDS_SDM            software deployment, e.g. "conda apptainer" to run
                        in the workflow's container (default "conda")
    XRDS_APPTAINER_PREFIX
                        where Snakemake stores the pulled container image
    XRDS_TEST_WORKDIR   run in this directory and keep it, instead of a
                        temporary one
    XRDS_UPDATE_EXPECTED=1
                        write the checksums of this run to expected.tsv
                        instead of comparing against it

Text results are compared by the md5 of their sorted lines, so a change in
any read, count or coordinate shows up. Plots and bigWigs are only checked to
exist and not be empty.
"""

import gzip
import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = HERE / "data"
CONFIG = HERE / "config.yaml"
EXPECTED = HERE / "expected.tsv"

# Text results compared with expected.tsv, relative to the work directory.
COMPARED = [
    "results/processed_files/*.bed",
    "results/*/*/*_length_distribution.txt",
    "results/*/*/*_sorted_*nucleotideTable.txt",
]


def gunzip(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(source, "rb") as fin, open(target, "wb") as fout:
        shutil.copyfileobj(fin, fout)


def link(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)


def prepare(workdir, config):
    """Puts the reference and the reads of every sample in place."""

    build = config["genome"]["build"]
    ref = workdir / "resources" / "ref_genomes" / build
    gunzip(DATA / "genome.fa.gz", ref / f"genome_{build}.fa")
    gunzip(DATA / "mappability.bed.gz", ref / f"mappability_{build}.bed")

    samples = workdir / "resources" / "samples"
    inputs = workdir / "resources" / "input"
    for name, meta in config["meta"].items():
        if name.startswith("xr_"):
            link(DATA / "xr.fastq.gz", samples / f"{name}.fastq.gz")
        elif meta["layout"] == "single":
            link(DATA / "ds_1.fastq.gz", samples / f"{name}.fastq.gz")
        elif name == "ds_pe_off":
            # The _R1/_R2 naming, which the workflow renames to _1/_2.
            link(DATA / "ds_1.fastq.gz", samples / f"{name}_R1.fastq.gz")
            link(DATA / "ds_2.fastq.gz", samples / f"{name}_R2.fastq.gz")
        else:
            link(DATA / "ds_1.fastq.gz", samples / f"{name}_1.fastq.gz")
            link(DATA / "ds_2.fastq.gz", samples / f"{name}_2.fastq.gz")

    link(DATA / "input_1.fastq.gz", inputs / "input_pe_1.fastq.gz")
    link(DATA / "input_2.fastq.gz", inputs / "input_pe_2.fastq.gz")
    link(DATA / "input_1.fastq.gz", inputs / "input_se.fastq.gz")


def snakemake(workdir, *args):
    conda_prefix = os.environ.get("XRDS_CONDA_PREFIX",
                                  str(REPO / ".snakemake" / "conda"))
    return subprocess.run(
        [sys.executable, "-m", "snakemake",
         "-s", str(REPO / "workflow" / "Snakefile"),
         "--directory", str(workdir),
         "--configfile", str(CONFIG),
         "--sdm", *os.environ.get("XRDS_SDM", "conda").split(),
         "--conda-prefix", conda_prefix,
         *(["--apptainer-prefix", os.environ["XRDS_APPTAINER_PREFIX"]]
           if "XRDS_APPTAINER_PREFIX" in os.environ else []),
         "--cores", os.environ.get("XRDS_TEST_CORES", "4"),
         *args],
        capture_output=True, text=True,
    )


def sorted_md5(path):
    lines = sorted(path.read_bytes().splitlines())
    return hashlib.md5(b"\n".join(lines)).hexdigest(), len(lines)


def checksums(workdir):
    found = {}
    for pattern in COMPARED:
        for path in sorted(workdir.glob(pattern)):
            md5, n = sorted_md5(path)
            found[str(path.relative_to(workdir))] = (md5, n)
    return found


def read_expected():
    expected = {}
    for line in EXPECTED.read_text().splitlines():
        if line and not line.startswith("#"):
            path, md5, n = line.split("\t")
            expected[path] = (md5, int(n))
    return expected


def write_expected(found):
    with open(EXPECTED, "w") as out:
        out.write("# path\tmd5 of sorted lines\tlines\n")
        for path, (md5, n) in sorted(found.items()):
            out.write(f"{path}\t{md5}\t{n}\n")


@pytest.fixture(scope="module")
def workdir(tmp_path_factory):
    keep = os.environ.get("XRDS_TEST_WORKDIR")
    workdir = Path(keep) if keep else tmp_path_factory.mktemp("integration")
    workdir.mkdir(parents=True, exist_ok=True)

    prepare(workdir, yaml.safe_load(CONFIG.read_text()))
    result = snakemake(workdir, "--keep-going")
    if result.returncode != 0:
        pytest.fail("Workflow failed:\n" + result.stderr[-5000:])
    return workdir


def test_all_targets_are_produced(workdir):
    result = snakemake(workdir, "-n")

    assert result.returncode == 0, result.stderr
    assert "Nothing to be done" in result.stdout + result.stderr


def test_results_are_not_empty(workdir):
    results = list((workdir / "results" / "processed_files").iterdir())

    assert results
    assert [p.name for p in results if p.stat().st_size == 0] == []


def test_text_results_match_expected(workdir):
    found = checksums(workdir)
    assert found, "no text results found"

    if os.environ.get("XRDS_UPDATE_EXPECTED") == "1":
        write_expected(found)
        pytest.skip(f"wrote {len(found)} checksums to {EXPECTED.name}")

    expected = read_expected()
    assert sorted(found) == sorted(expected), "different set of result files"
    changed = [path for path in expected if found[path] != expected[path]]
    assert changed == []
