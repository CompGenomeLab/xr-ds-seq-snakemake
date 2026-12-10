# XR-seq and Damage-seq workflows

This repository contains XR-seq and Damage-seq workflows.

## Version

Released versions are git tags; the latest is `v1.0.1` (2026-12-10), which is
what `main` holds. Development continues on `dev`.
Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

<br>

## Installation

- This workflow is prepared using 
    [Snakemake](https://snakemake.readthedocs.io/en/stable/) workflow management 
    system and [conda](https://docs.conda.io/en/latest/)

- To run the workflow, you should have conda installed for environment 
    management. All the other packages including Snakemake and their 
    dependencies can be obtained automatically through environments prepared 
    for each step of the workflow. You can follow the installation steps from 
    [the link](https://docs.conda.io/projects/conda/en/latest/user-guide/install/download.html).

- Initially, you should clone the repository and navigate into the directory: 

    ```
    git clone https://github.com/CompGenomeLab/xr-ds-seq-snakemake.git
        
    cd xr-ds-seq-snakemake
    ```

- Next, you should create a conda environment with the defined packages:

    ```
    conda create -c conda-forge -c bioconda -n snakemake snakemake=9.19.0

    conda activate snakemake

    pip install snakemake-executor-plugin-slurm
    ```
| Note: This workflow was developed and tested with conda version 26.1.1. Every environment in `workflow/envs/` lists its own channels (conda-forge, bioconda) together with `nodefaults`, so the channels in your `.condarc` are not used when Snakemake creates them. Your channel priority setting still applies: the environments are tested to resolve under strict channel priority. Setting it is not mandatory, but it is highly recommended for reproducibility. |  
| --- |

To set strict channel priority:

```
conda config --set channel_priority strict
```

<br>

## Directory Structure

This workflow is prepared according to the 
[structure](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html) 
recommended by Snakemake: 

- `config/`: contains the configuration files.

- `logs/`: contains the log files of each step. 
    This folder will automatically appear when you run the workflow.

- `resources/`: contains `samples/` where the raw XR-seq and Damage-seq data 
    are stored, `input/` where the input files are stored, 
    and `ref_genomes/` where the reference genome files are stored. 
    Reference genome files can be automatically produced by the workflows, 
    if they are properly defined in the config files.  

- `results/`: contains the generated files and figures. 
    This folder will automatically appear when you run the workflow.

- `workflow/`: contains `Snakefile`, the entry point of the workflow, 
    `envs/` where the environments are stored,
    `rules/` where the Snakemake rules are stored, 
    `scripts/` where the scripts used inside the rules are stored, 
    `schemas/` where the schema used to validate the configuration is stored, 
    and `report/` where the captions of the report figures are stored.

- `.tests/`: contains the unit, dry-run and integration tests (see Tests).

<br>

## Configuration file

Before running the workflow, you should edit the configuration files. 
Both XR-seq and Damage-seq workflows run with the same configuration files, 
namely: `config_initial.yaml` and `config.yaml`. 
In most of the cases, `config_initial.yaml` file shouldn't be modified 
by the user since it contains the configuration settings that are common for 
all XR-seq and Damage-seq experiments. Its values can be overridden at two
levels instead of editing the file:

- **All samples:** set the same key at the top level of `config.yaml`
    (e.g. an `XR:` block with `cutadapt_se: "..."`). Values in `config.yaml`
    take precedence; `config_initial.yaml` only fills in keys that are missing.
- **One sample:** set the key in that sample's `params` block under `meta`
    (see `params` below). This keeps a sample that needs different trimming
    from changing how every other sample is processed, so all samples stay
    reproducible from scratch.

A config example and description of each parameter for "config.yaml" are
given below:

```
meta: 
  NHF1_CPD_1h_XR_rep1:
    srr_id: "SRR3062593:SRR3062594:SRR3062595" 
    method: "XR"
    layout: "single"
    product: "CPD"
    simulation:
      enabled: True
      input: 
        name: "SRR5461463"
        layout: "paired"
  NHF1_CPD_1h_XR_rep2:
    srr_id: "SRR3062596:SRR3062597:SRR3062598" 
    method: "XR"
    layout: "single"
    product: "CPD"
    simulation:
      enabled: True
      input: 
        name: "SRR5461463"
        layout: "paired"
  NHF1_CPD_1h_DS_rep1:
    srr_id: "SRR5461433" 
    method: "DS"
    layout: "paired"
    product: "CPD"
    simulation:
      enabled: True
      input: 
        name: "SRR5461463"
        layout: "paired"
  NHF1_CPD_1h_DS_rep2:
    srr_id: "SRR5461434" 
    method: "DS"
    layout: "paired"
    product: "CPD"
    simulation:
      enabled: True
      input: 
        name: "SRR5461463"
        layout: "paired"

genome:
  build: "hg38"
  link: "ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/GRCh38.p14.genome.fa.gz"
  mappability: "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz"
```

- `meta`: contains the name of each sample w/o the extension.
    Using the given sample name, the workflow will look for `{SAMPLE}.fastq.gz` 
    as raw data. Therefore, the fastq file must be gzipped before running the 
    workflow. If the layout of the given sample is paired-end, the workflow will 
    look for `{SAMPLE}_R1.fastq.gz`, `{SAMPLE}_R2.fastq.gz` or 
    `{SAMPLE}_1.fastq.gz`, `{SAMPLE}_2.fastq.gz` as raw data. Therefore, 
    paired-end sample files must contain `_R1/2` or `_1/2` suffixes and the 
    suffixes should not be given to the sample names under `meta`. The 
    description of parameters under each sample name are below: 

    - `srr_id`: The SRR code of the sample. 

        - Raw data downloaded with the SRR codes is named after the sample
            (its name under `meta`).

        - If a sample has multiple SRR codes, then the code should be provided 
            in the given format: `SRRXXXXXXX:SRRXXXXXXX:SRRXXXXXXX` 

        - Optional. If it is not given, the raw data must already be in 
            `resources/samples/`: `{SAMPLE}.fastq.gz` for single-end, 
            `{SAMPLE}_1.fastq.gz`/`{SAMPLE}_2.fastq.gz` or 
            `{SAMPLE}_R1.fastq.gz`/`{SAMPLE}_R2.fastq.gz` for paired-end. 
            If that file is missing, the dry run (`-n`) fails and names it.

        - If the fastq file is already in `resources/samples/`, the workflow 
            uses it and does not download the SRR codes.

    - `method`: Whether the given sample is subjected to 
        XR-seq or Damage-seq experiments. 
        'XR' or 'DS' (case-insensitive).

    - `layout`: Whether the given sample is sequenced as 
        paired-end or single-end. 
        'Single' or 'Paired' (case-insensitive).

    - `product`: Damage type of each sample. It sets the motif that 
        Damage-seq reads are filtered by and the dinucleotides that are 
        plotted. The damages below are available and can be provided as 
        (case-insensitive):

        - (6-4)PP: `64`, `64pp`, `(6-4)pp`, `6-4pp`, `64-pp`;
        - CPD: `CPD`;
        - Cisplatin: `cisplatin`;
        - Oxaliplatin: `oxaliplatin`;
        - BPDE-dG: `bpdedg`;
        - No known damage motif: `NA` (reads are not filtered by motif). 

    - `simulation` (optional): Leaving it out turns simulation off.
    
        - `enabled`: True if you want to generate simulated reads of 
        your sample via [boquila](https://github.com/CompGenomeLab/boquila). 
        If not, False should be provided.

        - `input`: If simulation will be done without an input file, `input` 
                parameter and its subparameters should be removed.
                Contains `name` and `layout` parameters:
        
            - `name`: Simulation can be either done using the reference genome 
                or with a provided input file. If an input file
                will be used, its SRR code should be given. 
                If the srr file of the input is already provided in the 
                `resources/input/` directory in gzipped fastq format, 
                workflow will directly use that file. Even in that case,
                this parameter should be used as it will be used to set the name
                of the input file.

            - `layout`: Whether the given input file is sequenced as 
                paired-end or single-end. 
                'Single' or 'Paired' (case-insensitive).

    - `params` (optional): Overrides trimming and filtering settings of
        `config_initial.yaml` for **this sample only**; every other sample
        keeps the defaults. Use it when a library needs different settings,
        e.g. XR-seq reads sequenced longer than usual whose adapter differs
        beyond its first bases:

        ```
        HeLa_CPD_1h_XR:
          srr_id: "SRR17957010"
          method: "XR"
          layout: "single"
          product: "CPD"
          params:
            adaptor_se: "-a TGGAATTCTCGGGTGCCAAGG"
        ```

        Keys follow the names in `config_initial.yaml`, with the `_se` or
        `_pe` suffix matching the sample's `layout`. Only these keys are read
        per sample:

        | key | rule | meaning |
        |---|---|---|
        | `adaptor_se` / `adaptor_pe` | `cutadapt_se` / `cutadapt_pe` | adapter sequence(s) passed to cutadapt |
        | `cutadapt_se` / `cutadapt_pe` | `cutadapt_se` / `cutadapt_pe` | extra cutadapt options |
        | `samtools_se` / `samtools_pe` | `bam2bed_se` / `bam2bed_pe` | samtools view filter (MAPQ, flags) |

        A key that is not given falls back to the `XR` or `DS` block of
        `config_initial.yaml`. Settings outside this table (e.g. `filter`)
        cannot be set per sample.

- `genome`: Contains `build`, `link` and the optional `mappability`.

    - `build`: The name of the reference genome that the workflow will use.
        Any name desired by the user can be used.

    - `link`: The url of the reference fasta file to be retrieved. The file 
        should be gzipped.

    - If the genome file is already downloaded, `link` parameter can be set as 
        an empty string. The genome file should be stored in 
        `resources/ref_genomes/{build}/` named as `genome_{build}.fa` 
        where `{build}` should be the string given in `build` parameter.

    - In addition, if bowtie2 indexing is completed as well, it can be stored in
        `resources/ref_genomes/{build}/Bowtie2/`, with files having 
        `genome_{build}` prefix. 

    - `mappability`: The url of a BED file (gzipped or not) listing the
        mappable regions of the genome, e.g. Umap k50 for hg38:
        `https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz`. A single
        k-mer track is used for every sample. When given, sample reads,
        input reads and simulated reads are all kept only if they lie fully
        inside a mappable region (`bedtools intersect -u -f 1.0`). Filtering
        is done on the BED files after alignment, together with the `filter`
        regex; alignment and the simulation `.ron` regions are not changed.
        Leave it out or set it to an empty string to turn mappability
        filtering off. If the file is already downloaded, it can be stored as
        `resources/ref_genomes/{build}/mappability_{build}.bed`.

<br>

## Usage

After adjusting the configuration file, you can run the workflow 
from `xr-ds-seq-snakemake` directory.

    snakemake --sdm conda --cores <user_defined_cores> --keep-going --rerun-incomplete -pr 


| Note: To run the workflow on [Slurm Workload Manager](https://slurm.schedmd.com/srun.html) as set of jobs, `--profile` flag must be provided instead of `--cores`: |  
| --- |
    snakemake --profile config/slurm

An example of Slurm configuration file can be found in `config/slurm/config.yaml`.
Set the account, partition, qos and memory values in it for your cluster. Start
the command from a login node rather than from inside an interactive Slurm job;
the log of each job is written to `.snakemake/slurm_logs/`.

`--profile` flag can be used to run the pipeline without [Slurm Workload Manager](https://slurm.schedmd.com/srun.html). For this purpose, we have also provided a configuration file at `config/run/config.yaml`, which can be used as follows:
    
    snakemake --profile config/run

To run every step inside the workflow's container instead of creating the
conda environments locally, add `apptainer` to the software deployment
(requires [Apptainer](https://apptainer.org) or Singularity):

    snakemake --sdm conda apptainer --cores <user_defined_cores> --keep-going --rerun-incomplete -pr

The image (`ghcr.io/compgenomelab/xr-ds-seq-snakemake`) contains all
environments of `workflow/envs/` and is published for each release.

<br>

To generate detailed HTML report files, 
the code below should be run after workflow:

```
snakemake --report report.zip
```

<br>

## Use as a module

The workflow can be imported by another Snakemake workflow with the
[`module`](https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html#modules)
directive. `workflow/Snakefile` is the entry point:

```python
module xr_ds:
    snakefile: "path/to/xr-ds-seq-snakemake/workflow/Snakefile"
    config: config["xr_ds"]
    prefix: "xr_ds"

use rule * from xr_ds exclude all as xr_ds_*
```

The config passed to the module only has to contain `meta` and `genome`; the
method defaults from `config/config_initial.yaml` are filled in by the workflow
itself, because Snakemake skips a module's own `configfile:` statements.
Per-sample `params` blocks (see the configuration section) work the same way
inside the module and must be passed through in `meta`.

`prefix` relocates every input, output, log and benchmark of the module, so
sample files are read from `xr_ds/resources/samples/` and results are written to
`xr_ds/results/` instead of the importing workflow's own directories. Leave it
out to share those directories.

Rule `all` collects the outputs of every sample and is excluded above, since the
importing workflow defines its own target rule. To depend on the same set of
files, drop `exclude all` and use `rules.xr_ds_all.input`.

<br>

## Tests

Tests are run with `pytest` from the repository root, in an environment with
Snakemake and `pytest`:

```
pytest .tests/unit       # helper scripts, a few seconds
pytest .tests/dryrun     # config validation and dry runs, a few minutes
pytest .tests/integration
```

The integration test runs the whole workflow with conda environments on small
NHF1 XR-seq, Damage-seq and input samples against a slice of hg38 chr21, then
compares the text results with `.tests/integration/expected.tsv`. The first run
builds the environments and takes about 15 minutes. GitHub Actions runs the
unit and dry-run tests on every push, and the integration test on pull requests
to `dev` and `main`.
