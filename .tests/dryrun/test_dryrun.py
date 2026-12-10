"""
Dry runs of the workflow: config validation, the parameters that sample
settings resolve to, and import as a Snakemake module. Nothing is executed,
so no data, conda environments or network access are needed.

    pytest .tests/dryrun
"""

import copy
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
SNAKEFILE = REPO / "workflow" / "Snakefile"

GENOME = {
    "build": "hg38",
    "link": "https://example.org/genome.fa.gz",
    "mappability": "https://example.org/mappability.bed.gz",
}

SAMPLE = {
    "srr_id": "SRR0000001",
    "method": "XR",
    "layout": "single",
    "product": "CPD",
    "simulation": {"enabled": False},
}

PYRIMIDINE_DINUC = "-f 'CC','CT','TC','TT'"
GUANINE_DINUC = "-f 'GG'"
ALL_DINUC = "-f 'AA,AC,AG,AT,CA,CC,CG,CT,GA,GC,GG,GT,TA,TC,TG,TT'"
PYRIMIDINE_MOTIF = "-r '.{4}(c|t|C|T){2}.{4}'"
GUANINE_MOTIF = "-r '.{4}(g|G){2}.{4}'"


def sample(**changes):
    """SAMPLE with the given keys replaced; a value of None removes the key."""
    s = copy.deepcopy(SAMPLE)
    for key, value in changes.items():
        if value is None:
            s.pop(key, None)
        else:
            s[key] = value
    return s


def dryrun(tmp_path, meta, *targets, genome=GENOME, extra=None):
    config = {"meta": meta, "genome": genome, **(extra or {})}
    configfile = tmp_path / "config.yaml"
    configfile.write_text(yaml.safe_dump(config))
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE),
         "--directory", str(tmp_path), "--configfile", str(configfile),
         "-n", "-p", "--forceall", *targets],
        capture_output=True, text=True,
    )


def target(name, method, kind="dinucleotideTable.pdf"):
    return f"results/processed_files/{name}_hg38_{method}_{kind}"


################### Repository configs #########################################

@pytest.mark.parametrize("configfile", sorted(
    p.name for p in (REPO / "config").glob("config*.yaml")
    if p.name != "config_initial.yaml"))
def test_repository_configs_are_valid(configfile, tmp_path):
    # Samples without srr_id are read from resources/samples/: stand in empty
    # files for them, as this test checks the config, not the data.
    meta = yaml.safe_load((REPO / "config" / configfile).read_text())["meta"]
    samples = tmp_path / "resources" / "samples"
    samples.mkdir(parents=True)
    for name, s in meta.items():
        if not s.get("srr_id"):
            paired = s["layout"].lower() == "paired"
            for suffix in (["_1", "_2"] if paired else [""]):
                (samples / f"{name}{suffix}.fastq.gz").touch()

    result = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE),
         "--directory", str(tmp_path),
         "--configfile", str(REPO / "config" / configfile),
         "-n", "--quiet", "rules"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def test_readme_example_matches_config():
    readme = (REPO / "README.md").read_text()
    start = readme.index("```\nmeta:") + len("```\n")
    example = yaml.safe_load(readme[start:readme.index("```", start)])
    config = yaml.safe_load((REPO / "config" / "config.yaml").read_text())
    assert example == config, (
        "The config example in README.md and config/config.yaml differ")


################### Valid configs ##############################################

@pytest.mark.parametrize("product, dinuc", [
    ("CPD", PYRIMIDINE_DINUC),
    ("cpd", PYRIMIDINE_DINUC),
    ("(6-4)PP", PYRIMIDINE_DINUC),
    ("64-pp", PYRIMIDINE_DINUC),
    ("Cisplatin", GUANINE_DINUC),
    ("cisPlatin", GUANINE_DINUC),
    ("oxaliplatin", GUANINE_DINUC),
    ("BPDEdG", GUANINE_DINUC),
    ("NA", ALL_DINUC),
])
def test_product_sets_plotted_dinucleotides(tmp_path, product, dinuc):
    result = dryrun(tmp_path, {"s": sample(product=product)}, target("s", "XR"))

    assert result.returncode == 0, result.stderr
    assert dinuc in result.stdout


@pytest.mark.parametrize("product, motif", [
    ("CPD", PYRIMIDINE_MOTIF),
    ("6-4pp", PYRIMIDINE_MOTIF),
    ("cisplatin", GUANINE_MOTIF),
    ("bpdedg", GUANINE_MOTIF),
    ("na", "-r '.{10}'"),
])
def test_product_sets_damage_seq_motif(tmp_path, product, motif):
    meta = {"s": sample(method="DS", layout="paired", product=product)}

    result = dryrun(tmp_path, meta, target("s", "DS", "filt_dinucleotideTable.pdf"))

    assert result.returncode == 0, result.stderr
    assert motif in result.stdout


def test_method_and_layout_are_case_insensitive(tmp_path):
    meta = {"s": sample(method="ds", layout="Single")}

    result = dryrun(tmp_path, meta, target("s", "DS"))

    assert result.returncode == 0, result.stderr


def test_simulation_block_is_optional(tmp_path):
    result = dryrun(tmp_path, {"s": sample(simulation=None)})

    assert result.returncode == 0, result.stderr
    assert "simulation_xr" not in result.stdout


def test_sample_params_override_defaults(tmp_path):
    meta = {
        "own": sample(params={"adaptor_se": "-a TGGAATTCTCGGGTGCCAAGG"}),
        "default": sample(),
    }

    result = dryrun(tmp_path, meta,
                    "results/XR/own/own_cutadapt.fastq.gz",
                    "results/XR/default/default_cutadapt.fastq.gz")

    assert result.returncode == 0, result.stderr
    assert result.stdout.count("-a TGGAATTCTCGGGTGCCAAGG ") == 1


def test_mappability_is_optional(tmp_path):
    genome = {k: v for k, v in GENOME.items() if k != "mappability"}

    result = dryrun(tmp_path, {"s": sample()}, genome=genome)

    assert result.returncode == 0, result.stderr
    assert "mappability_download" not in result.stdout


def test_sample_with_srr_id_is_downloaded(tmp_path):
    meta = {"se": sample(), "pe": sample(layout="paired", srr_id="SRR1:SRR2")}

    result = dryrun(tmp_path, meta, "resources/samples/se.fastq.gz",
                    "resources/samples/pe_1.fastq.gz")

    assert result.returncode == 0, result.stderr
    assert "rule sra_se:" in result.stdout
    assert "rule sra_pe:" in result.stdout


@pytest.mark.parametrize("layout, files", [
    ("single", ["s.fastq.gz"]),
    ("paired", ["s_1.fastq.gz", "s_2.fastq.gz"]),
    ("paired", ["s_R1.fastq.gz", "s_R2.fastq.gz"]),
], ids=["single", "paired", "paired-R1-R2"])
def test_local_sample_is_not_downloaded(tmp_path, layout, files):
    samples = tmp_path / "resources" / "samples"
    samples.mkdir(parents=True)
    for f in files:
        (samples / f).touch()

    result = dryrun(tmp_path, {"s": sample(srr_id=None, layout=layout)})

    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule sra_" not in result.stdout


@pytest.mark.parametrize("layout, missing", [
    ("single", "resources/samples/s.fastq.gz"),
    ("paired", "resources/samples/s_R1.fastq.gz"),
], ids=["single", "paired"])
def test_local_sample_without_file_is_missing_input(tmp_path, layout, missing):
    result = dryrun(tmp_path, {"s": sample(srr_id=None, layout=layout)})

    assert result.returncode != 0
    assert "MissingInputException" in result.stdout + result.stderr
    assert missing in result.stdout + result.stderr


################### Invalid configs ############################################

@pytest.mark.parametrize("meta, message", [
    ({"s": sample(product="CPDs")}, "unknown product 'CPDs'"),
    ({"s": sample(layout="singel")}, "'singel' does not match"),
    ({"s": sample(method="XRseq")}, "'XRseq' does not match"),
    ({"s": sample(method=None)}, "'method' is a required property"),
    ({"s": sample(simualtion={"enabled": True})}, "'simualtion' was unexpected"),
    ({"s": sample(params={"cutadapt_SE": "-m 10"})}, "'cutadapt_SE' was unexpected"),
    ({"s": sample(simulation={"enabled": True, "input": {"name": "i"}})},
     "'layout' is a required property"),
    ({}, "should be non-empty"),
], ids=["product", "layout", "method", "missing-method", "misspelled-key",
        "misspelled-param", "input-without-layout", "no-samples"])
def test_invalid_config_is_rejected(tmp_path, meta, message):
    result = dryrun(tmp_path, meta)

    assert result.returncode != 0
    assert message in result.stdout + result.stderr


def test_misspelled_method_default_is_rejected(tmp_path):
    result = dryrun(tmp_path, {"s": sample()}, extra={"XR": {"adapter_se": "-a A"}})

    assert result.returncode != 0
    assert "'adapter_se' was unexpected" in result.stdout + result.stderr


################### Module import ##############################################

def test_workflow_imports_as_module(tmp_path):
    (tmp_path / "Snakefile").write_text(f"""
module xr_ds:
    snakefile: "{SNAKEFILE}"
    config: config["xr_ds"]
    prefix: "xr_ds"

use rule * from xr_ds as xr_ds_*
""")
    configfile = tmp_path / "config.yaml"
    configfile.write_text(yaml.safe_dump(
        {"xr_ds": {"meta": {"s": sample()}, "genome": GENOME}}))

    result = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(tmp_path / "Snakefile"),
         "--directory", str(tmp_path), "--configfile", str(configfile),
         "-n", "--quiet", "rules"],
        capture_output=True, text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert "xr_ds_cutadapt_se" in result.stdout
