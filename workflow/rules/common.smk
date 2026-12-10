#!/bin/env python

import warnings
import os
import subprocess
import yaml

from snakemake.utils import validate

################### Script Paths ###############################################

# The workflow's own directories, resolved once from the location of this file.
# A plain "workflow/scripts/..." string in a shell command is resolved against
# the working directory, which belongs to the importing workflow when this
# pipeline is used with the `module` directive, so it would no longer point
# here.
WORKFLOW_DIR = os.path.dirname(
    workflow.current_basedir.get_path_or_uri(secret_free=False)
)
SCRIPTS_DIR = os.path.join(WORKFLOW_DIR, "scripts")


def scriptPath(name):
    """
    Absolute path to one of the workflow's own scripts.

    Rules pass the result through `params`, because a `shell:` string is
    re-formatted in the namespace of the importing workflow, where the names
    defined in this file do not exist.
    """

    local = os.path.join(SCRIPTS_DIR, name)

    if os.path.exists(local):
        return local

    # The workflow itself was loaded from a remote location, so there is no
    # local scripts directory and the files have to come from the source cache.
    return workflow.source_path(f"../scripts/{name}")


if not os.path.isdir(SCRIPTS_DIR):
    # The source cache only materialises the files it is asked for. The two
    # modules that the scripts import by name are requested here so that they
    # end up in the same directory as their importers.
    workflow.source_path("../scripts/fasta.py")
    workflow.source_path("../scripts/sequence.py")

################### Configuration ##############################################


def setDefaults(config, defaults):
    """
    Fills in the keys that config does not define, recursing into nested
    dictionaries.
    """

    for key, value in defaults.items():
        if isinstance(value, dict) and isinstance(config.get(key), dict):
            setDefaults(config[key], value)
        elif key not in config:
            config[key] = value


# Snakemake skips `configfile:` statements when a workflow is used as a module,
# because the importing workflow supplies the config itself. The method
# defaults are therefore loaded from the workflow's own directory, so that an
# importing workflow only has to provide "meta" and "genome".
with open(workflow.source_path("../../config/config_initial.yaml")) as initial_config:
    setDefaults(config, yaml.safe_load(initial_config))

validate(config, "../schemas/config.schema.yaml")

################### Damage types ###############################################

# Accepted spellings of each damage type (lowercase), mapped to one name.
PRODUCT_ALIASES = {
    "cpd": "CPD",
    "64": "64PP",
    "64pp": "64PP",
    "(6-4)pp": "64PP",
    "6-4pp": "64PP",
    "64-pp": "64PP",
    "cisplatin": "CISPLATIN",
    "oxaliplatin": "OXALIPLATIN",
    "bpdedg": "BPDEDG",
    "na": "NA",
}

# Motif that Damage-seq reads must carry at the damage site, by damage type.
PYRIMIDINE_DIMER = "'.{4}(c|t|C|T){2}.{4}'"
GUANINE_DIMER = "'.{4}(g|G){2}.{4}'"
PRODUCT_MOTIF = {
    "CPD": PYRIMIDINE_DIMER,
    "64PP": PYRIMIDINE_DIMER,
    "CISPLATIN": GUANINE_DIMER,
    "OXALIPLATIN": GUANINE_DIMER,
    "BPDEDG": GUANINE_DIMER,
    "NA": "'.{10}'",
}

# Dinucleotides shown in the dinucleotide plots, by damage type.
ALL_DINUCLEOTIDES = ",".join(a + b for a in "ACGT" for b in "ACGT")
PRODUCT_DINUC = {
    "CPD": "'CC','CT','TC','TT'",
    "64PP": "'CC','CT','TC','TT'",
    "CISPLATIN": "'GG'",
    "OXALIPLATIN": "'GG'",
    "BPDEDG": "'GG'",
    "NA": f"'{ALL_DINUCLEOTIDES}'",
}


def normalizeProduct(sample, product):
    """
    The single name of a damage type, from any of its accepted spellings.
    """

    name = PRODUCT_ALIASES.get(str(product).lower().strip())
    if name is None:
        raise ValueError(
            f"Sample '{sample}' has unknown product '{product}'. Accepted "
            f"values (case-insensitive): {', '.join(PRODUCT_ALIASES)}."
        )
    return name


def normalizeMeta(metadata):
    """
    Rewrites the case-insensitive sample settings to one spelling, so the rest
    of the workflow can compare them directly: method in upper case, layouts
    in lower case and product as its single name. A sample without a
    `simulation` block gets simulation turned off.
    """

    for sample, meta in metadata.items():
        meta["method"] = meta["method"].upper()
        meta["layout"] = meta["layout"].lower()
        meta["product"] = normalizeProduct(sample, meta["product"])
        meta.setdefault("simulation", {"enabled": False})
        if "input" in meta["simulation"]:
            sim_input = meta["simulation"]["input"]
            sim_input["layout"] = sim_input["layout"].lower()


normalizeMeta(config["meta"])

################### Helper Functions ###########################################


def outDir(path):
    """
    Directory holding the given output file. Used instead of hardcoded
    "results/..." strings so that temporary files follow the outputs when an
    importing workflow relocates them with the module `prefix` option.
    """

    return os.path.dirname(str(path)) or "."


def bowtie2Prefix(index):
    """
    Strips the ".1.bt2" suffix off a bowtie2 index file to get the prefix that
    bowtie2 expects. Derived from the index path rather than hardcoded so that
    it stays in sync with the module `prefix` option.
    """

    return str(index)[: -len(".1.bt2")]


def mappabilityLink():
    """
    Url of the mappability BED given under `genome`, or an empty string when
    mappability filtering is turned off.
    """

    return config["genome"].get("mappability") or ""


def mappabilityInput(wildcards):
    """
    The downloaded mappability BED as a rule input, or nothing when mappability
    filtering is turned off.

    Used rules: sort_filter, filter_input, filter_sim
    """

    if mappabilityLink():
        return (
            f"resources/ref_genomes/{wildcards.build}/mappability_{wildcards.build}.bed"
        )
    return []


def getMethodParams(wildcards, metadata, parameter, XR, DS):
    """
    Retrieves the given parameters from config_initial.yaml, unless the sample
    overrides them in its own `params` block, e.g.

        meta:
          sample:
            params:
              adaptor_se: "-a TGGAATTCTCGGGTGCCAAGG"

    Overrides apply to that sample only, so a library that needs different
    trimming does not change the defaults used for every other sample.

    Used rules: cutadapt_se, cutadapt_pe, bam2bed_se, bam2bed_pe
    """

    sample_meta = metadata[wildcards.samples]
    method = sample_meta["method"].upper()
    layout = sample_meta["layout"].lower()
    lo = "se" if layout == "single" else "pe"
    key = f"{parameter.lower()}_{lo}"

    overrides = sample_meta.get("params") or {}
    if key in overrides:
        return overrides[key]

    return XR[key] if method == "XR" else DS[key]


def getPossibleInputNames(metadata):
    """
    Gets all the possible SRR ids for input files if there is one.

    Used rules: sra_se_input, sra_pe_input
    """

    input_list = []
    for sample in metadata.keys():
        if "input" in metadata[sample]["simulation"]:
            input_list.append(metadata[sample]["simulation"]["input"]["name"])

    return input_list


def getSRRSamples(metadata):
    """
    Regex of the samples that have an srr_id, for wildcard_constraints.

    Samples without one must be supplied in resources/samples/, so no
    download rule may produce their fastq. "(?!)" never matches, for a
    config in which no sample has an srr_id.

    Used rules: sra_se, sra_pe
    """

    samples = [s for s, m in metadata.items() if m.get("srr_id")]
    return "|".join(samples) if samples else "(?!)"


def getSRR(wildcards, metadata):
    """
    Gets the SRR id of the sample.

    Used rules: sra_se, sra_pe
    """

    srr = metadata[wildcards.samples].get("srr_id")
    if not srr:
        raise ValueError(
            f"{wildcards.samples}: no srr_id; provide "
            f"resources/samples/{wildcards.samples}*.fastq.gz"
        )
    return srr


def input4rule(
    wildcards, metadata, rule_name, filtered=False, build=config["genome"]["build"]
):
    """
    Retreives the input file/s for given rule.

    Used rules: sort_filter, bed2fasta_input, bam_correlation, nucleotide_table,
                simulation_ds, simulation_xr
    """

    if rule_name == "sort_filter":

        layout = metadata[wildcards.samples]["layout"].lower()
        lo = "se" if layout == "single" else "pe"
        return f"results/{{method}}/{{samples}}/{{samples}}_{{build}}_{lo}.bed"

    elif rule_name == "bed2fasta_input":

        for sample, value in metadata.items():
            if "input" in value["simulation"]:
                if value["simulation"]["input"]["name"] == wildcards.samples:
                    layout = value["simulation"]["input"]["layout"].lower()
                    break

        lo = "se" if layout == "single" else "pe"
        return f"results/input/{{samples}}/{{samples}}_{{build}}_{lo}.bed"

    elif rule_name == "bam_correlation":

        inputList = []
        for sample in metadata.keys():
            lo = "se" if metadata[sample]["layout"].lower() == "single" else "pe"
            method = metadata[sample]["method"].upper()
            inputList.append(
                f"results/{method}/{sample}/{sample}_cutadapt_{lo}_{build}_sorted.bam"
            )

        return inputList

    elif rule_name == "bam_correlation_idx":

        inputList = []
        for sample in metadata.keys():
            lo = "se" if metadata[sample]["layout"].lower() == "single" else "pe"
            method = metadata[sample]["method"].upper()
            inputList.append(
                f"results/{method}/{sample}/{sample}_cutadapt_{lo}_{build}_sorted.bam.bai"
            )

        return inputList

    elif rule_name == "nucleotide_table":

        method = metadata[wildcards.samples]["method"].upper()
        if method == "XR":
            ext = "_lengthMode.fa"
        elif method == "DS":
            ext = "_sorted_filt_10.fa" if filtered else "_sorted_10.fa"

        return f"results/{{method}}/{{samples}}/{{samples}}_{{build}}{ext}"

    elif rule_name == "simulation_xr" or rule_name == "simulation_ds":

        if "input" in metadata[wildcards.samples]["simulation"]:
            input_name = metadata[wildcards.samples]["simulation"]["input"]["name"]
            return f"results/input/{input_name}/{input_name}_{build}.fasta"
        else:
            return f"resources/ref_genomes/{build}/genome_{build}.ron"


def getMotif(sample, product):
    """
    Filters reads with a motif based on the damage type of the damage-seq
    sample.

    Used rules: filtbyMotifs
    """

    return PRODUCT_MOTIF[normalizeProduct(sample, product)]


def getDinuc(sample, product):
    """
    Selects the nucleotides to plot based on the damage type of the sample.

    Used rules: plot_nuc, plot_nuc_sim
    """

    return PRODUCT_DINUC[normalizeProduct(sample, product)]


def lineNum(file):
    """
    Calculates the line number of a given file.
    """

    linenum = 0
    if os.path.exists(file):
        with open(file) as f:
            for line in f:
                linenum += 1

    warnMessage = f"\n{file} file is empty!\n"

    if linenum == 0 and os.path.exists(file):
        warnings.warn(warnMessage)

    return linenum


def mappedReads(*files):
    """
    Sums the line number of all given files. Used for calculated mapped reads
    of a sample.

    Used rules: genomecov_ds, genomecov_xr, genomecov_sim
    """

    lineNumber = 0
    for file in files:
        lineNumber += lineNum(str(file))

    return lineNumber


def allInput(build, metadata):
    """
    Returns the names of the output files to be produced when the pipeline ends.

    Used rules: all (this is the name of the rule)
    """

    inputList = []
    for sample in metadata.keys():

        method = metadata[sample]["method"].upper()
        sdir = "results/processed_files"
        sprefix = f"{sample}_{build}_{method}"
        layout = metadata[sample]["layout"]
        simulation = metadata[sample]["simulation"]["enabled"]

        if layout.lower() == "single":
            inputList.append(f"{sdir}/{sample}_fastqc.html")
        elif layout.lower() == "paired":
            inputList.append(f"{sdir}/{sample}_1_fastqc.html")
            inputList.append(f"{sdir}/{sample}_2_fastqc.html")

        inputList.append(f"{sdir}/{sprefix}_nucleotideTable.pdf")
        inputList.append(f"{sdir}/{sprefix}_dinucleotideTable.pdf")
        inputList.append(f"{sdir}/{sprefix}_filt_nucleotideTable.pdf")
        inputList.append(f"{sdir}/{sprefix}_filt_dinucleotideTable.pdf")
        inputList.append(f"{sdir}/{sprefix}_length_distribution.pdf")
        inputList.append(f"{sdir}/{sprefix}_plus.bed")
        inputList.append(f"{sdir}/{sprefix}_minus.bed")
        inputList.append(f"{sdir}/{sprefix}_plus.bw")
        inputList.append(f"{sdir}/{sprefix}_minus.bw")

        if simulation:
            inputList.append(f"{sdir}/{sprefix}_sim_nucleotideTable.pdf")
            inputList.append(f"{sdir}/{sprefix}_sim_dinucleotideTable.pdf")
            inputList.append(f"{sdir}/{sprefix}_sim_plus.bed")
            inputList.append(f"{sdir}/{sprefix}_sim_minus.bed")
            inputList.append(f"{sdir}/{sprefix}_sim_plus.bw")
            inputList.append(f"{sdir}/{sprefix}_sim_minus.bw")

    # if len(metadata.keys()) > 1:

    #     inputList.append(f"{sdir}/scatterplot_PearsonCorr_bigwigScores.pdf")
    #     inputList.append(f"{sdir}/PearsonCorr_bigwigScores.tab")
    #     inputList.append(f"{sdir}/heatmap_SpearmanCorr_readCounts.pdf")
    #     inputList.append(f"{sdir}/SpearmanCorr_readCounts.tab")
    #     inputList.append(f"{sdir}/PCA_readCounts.pdf")

    # print(inputList)
    return inputList

################################################################################
