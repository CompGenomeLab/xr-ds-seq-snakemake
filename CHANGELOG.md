# Changelog

All notable changes to this workflow are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Versions are git tags; this file starts at v1.0, and earlier versions are
described only by their tags.

## [Unreleased]

## [1.1] - 2026-12-10

### Fixed

- A sample without `srr_id` whose fastq was not in `resources/samples/`
  produced empty fastq files, and the run failed many rules later in
  `sort_filter`. The SRA download rules now run only for samples with an
  `srr_id`, so such a sample fails the dry run with a `MissingInputException`
  that names the file. The download rules also fail on an empty SRR list or
  an empty output (#3).
- The SRA download rules left every `.sra` file (and, in `sra_pe_input`,
  both uncompressed mates) in `resources/*/tmp/`, about 130 GB for one
  large paired-end input run. Each job now uses its own tmp directory,
  removes each run's files once they are compressed, and removes the tmp
  directory and any partial output when it fails (#4).
- `prefetch` no longer stops at its default 20 GB limit for large runs.

### Changed

- The SRA download rules share one script, `sra_download.sh`. It extracts
  with `fasterq-dump --threads` and compresses with `pigz` (both mates at
  once) straight into the output, instead of single-threaded `gzip` on an
  extra uncompressed copy, which took about 4 of 5.5 hours for a 149 M
  read-pair run. The reads written are unchanged. The `sra` env adds
  `pigz`; the container image is `:v1.1` (#4).
- Rule logs no longer have the dated "Success!"/"Process failed..." lines;
  they hold only the tools' own output. Shell steps run plain commands in
  Snakemake's strict mode instead of hand-written error handling, so any
  failing command fails the job. `simulation.sh` also removes its
  intermediate files when it fails.
- Rules that repeated another rule's commands (the `_input`, `_sim`,
  `_after_filt` and `_pe`/`_xr` variants) now reuse it with
  `use rule ... with:`. Rule names, file paths and results are unchanged:
  the integration test's results match v1.0 exactly.

### Removed

- The analyses across all samples (`index_bam`, `bam_correlation`,
  `plot_bam_corr`: multiBamSummary correlation and PCA plots), which no
  target requested. The workflow processes each sample on its own. The
  `deeptools` env and its report captions are gone too, so the container
  image no longer carries deeptools.

## [1.0.1] - 2026-12-10

### Fixed

- Container image envs were not found when this workflow is used as a
  `github()` module ("Unable to find environment in container image").
  Snakemake reads module files through `git show`, which drops the final
  newline, so every env hashed differently from the image. Env files now
  end without a newline (CI-enforced), the Dockerfile is regenerated, and
  the image is `:v1.0.1`.

## [1.0] - 2026-12-09

Changes since v0.9.

### Added

- Per-sample overrides of trimming and filtering parameters (`adaptor_*`,
  `cutadapt_*`, `samtools_*`) in a `params` block under the sample in `meta`.
- Optional mappability filtering: with `genome.mappability` set, sample, input
  and simulated reads are kept only if they lie fully inside a mappable region.
- The workflow can be imported by another Snakemake workflow with the `module`
  directive, including the `prefix` option.
- The configuration is validated against `workflow/schemas/config.schema.yaml`
  at startup; misspelled keys and invalid values stop the run with an error.
- Damage type aliases: `64`, `64pp`, `(6-4)pp`, `6-4pp`, `64-pp` for (6-4)PP,
  `bpdedg` for BPDE-dG, and `NA` for reads not filtered by motif. Method,
  layout and product values are case-insensitive.
- Unit, dry-run and integration tests under `.tests/`. The integration test
  runs every layout and input option on NHF1 XR-seq, Damage-seq and input
  reads against a slice of hg38 chr21.
- GitHub Actions: format, lint, unit and dry-run tests on every push; the
  integration test on pull requests to `dev` and `main`.
- A container image with all conda environments,
  `ghcr.io/compgenomelab/xr-ds-seq-snakemake`, built for each release tag.
  Run with `--sdm conda apptainer`.
- `utils` conda environment for the rules that use `wget`, `gzip` or Python.
- Captions for every figure and table in the Snakemake report.
- `.snakemake-workflow-catalog.yml` for the Snakemake Workflow Catalog.

### Changed

- XR-seq single-end trimming now keeps only adapter-trimmed reads of 13–35 nt
  (`cutadapt_se: "--discard-untrimmed -m 13 -M 35"`). This changes the output
  of XR-seq single-end samples processed with earlier versions.
- BPDE-dG dinucleotide plots show GG; `NA` samples show all 16 dinucleotides.
- A sample without a `simulation` block has simulation turned off.
- Every conda environment lists its channels (conda-forge, bioconda) with
  `nodefaults`, so channels from `.condarc` are not used. Tool versions are
  unchanged.
- `_R1`/`_R2` files are hard-linked to `_1`/`_2` instead of moved, so the
  original names stay in place.
- The container image moves from `docker://azgarian/snakemake` to GHCR and is
  regenerated from the current environments.
- Rules are formatted with snakefmt.
- The SLURM profile uses `snakemake-executor-plugin-slurm` instead of
  `cluster-generic`: Snakemake now sees when a job fails or is killed. Jobs
  request memory per rule (measured on full-size samples) and 7 days of
  runtime. Job logs move from `logs/cluster/` to `.snakemake/slurm_logs/`.
- The profiles no longer set `rerun-triggers: mtime`, so changed parameters,
  code or inputs rerun the affected jobs.
- `config/config.yaml` holds the NHF1 example from the README instead of test
  samples without data.
- Snakemake 9 or later is required.
- GNU `sort` writes its temporary files next to the output instead of `/tmp`.

### Fixed

- Unknown or missing damage types (e.g. `bpdedg`, `NA`, `64-pp`) no longer
  pass `None` silently to the motif filter and dinucleotide plots.
- Lowercase methods no longer fail the wildcard constraint.
- Re-running after `_R1`/`_R2` files were renamed no longer schedules the
  sample to be downloaded and processed again.
- Error messages of shell commands no longer flow into the data of the next
  command in a pipe (`|&`), where they could end up inside BED or BAM output.
- The R plots name the plot they save, so R does not write `Rplots.pdf`.

### Removed

- The root `Snakefile`; Snakemake finds `workflow/Snakefile` from the
  repository root.
- The unused `cutadapt_alt` default, `csv2config.py`, the configuration and SRA
  search notebooks, `report/`, and the old generated rule tests.
- `workflow/envs/user-settings.mkfg`; sra-tools needs no configuration file.

[Unreleased]: https://github.com/CompGenomeLab/xr-ds-seq-snakemake/compare/v1.1...dev
[1.1]: https://github.com/CompGenomeLab/xr-ds-seq-snakemake/compare/v1.0.1...v1.1
[1.0.1]: https://github.com/CompGenomeLab/xr-ds-seq-snakemake/compare/v1.0...v1.0.1
[1.0]: https://github.com/CompGenomeLab/xr-ds-seq-snakemake/compare/v0.9...v1.0
