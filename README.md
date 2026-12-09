# `simulation-mode` branch: input and genome simulations side by side

This branch exists for one task: **simulating XR-seq / Damage-seq reads with
both simulation sources in the same run**, and keeping the analysis that used
those runs to decide which source to normalise with. It is not a general
release of the pipeline. For general use (installation, configuration, every
other parameter) see the README on `main`.

## Version

| | |
|---|---|
| Branched from | `main` at `9fb2ef4` = release **v0.9** + maintenance commits |
| Compatible with | v0.9 configs. Every v0.9 config runs unchanged; `modes` is optional |
| Not included | v1.0 changes (per-sample `params`, XR trimming default); see [Relation to other branches](#relation-to-other-branches) |

## Why

XR-seq and Damage-seq signals are normalised by simulated reads produced with
[boquila](https://github.com/CompGenomeLab/boquila). Boquila can draw those
reads from two sources:

| Mode | Source | Models copy number and coverage of the cells? |
|---|---|---|
| `input` | an input DNA-seq library of the same cells | yes |
| `genome` | the reference genome (`genome_<build>.ron`) | no |

On `main` a sample gets exactly one of them: `input` if its config has a
`simulation:input` block, `genome` otherwise. Comparing the two meant editing
the config and rerunning, and both runs wrote the same `_sim` file names. This
branch removes that limitation.

## What this branch changes

Compared with `main`:

- **`simulation: modes`** per sample: `["input"]`, `["genome"]` or both.
  Without `modes` the old behaviour is kept, so existing configs run
  unchanged.
- **Separate outputs per mode.** Genome-mode files carry `_noinput` after
  `_sim`; input-mode files keep the plain `_sim` name:

  | Mode | Example output |
  |---|---|
  | `input` | `results/processed_files/<sample>_hg38_XR_sim_plus.bw` |
  | `genome` | `results/processed_files/<sample>_hg38_XR_sim_noinput_plus.bw` |

  This is done with a `{sim}` wildcard (`""` or `"_noinput"`) on every
  simulation rule: `simulation_xr`, `simulation_ds`, `nucleotide_table_*_sim`,
  `plot_nuc_sim`, `sep_strands_sim`, `genomecov_sim`, `bedGraphToBigWig_sim`.
  Logs and benchmarks are split the same way.
- **Safe parallel runs.** `workflow/scripts/simulation.sh` writes its
  temporary FASTA per mode (`*_input.fa` / `*_genome.fa`). Both modes read the
  same BED, and previously both wrote `<bed>.fa`, so running them at the same
  time corrupted each other's input.
- **Config check at startup.** An unknown mode, an empty list, or `"input"`
  without a `simulation:input` block stops the workflow with an error naming
  the sample.
- **`analysis/sim_mode_check/`**: the archived comparison of the two modes on
  HeLa XR-seq (below).

## Usage

```yaml
meta:
  HeLa_CPD_1h_XR:
    srr_id: "SRR17957010"
    method: "XR"
    layout: "single"
    product: "CPD"
    simulation:
      enabled: True
      modes: ["input", "genome"]     # both; or ["input"] / ["genome"]
      input:                         # required only when modes has "input"
        name: "SRR11147234"
        layout: "paired"
```

| `modes` given? | `input` block? | Simulations run |
|---|---|---|
| no | yes | `input` (as on `main`) |
| no | no | `genome` (as on `main`) |
| `["input", "genome"]` | yes | both |
| `["genome"]` | either | `genome` |
| `["input"]` | no | error |

Run the workflow as on `main`:

```bash
snakemake --use-conda --cores <n> --keep-going --rerun-incomplete -pr
# or on SLURM
snakemake --profile config/slurm
```

`config/config.yaml` on this branch is the NHF1 example from `main`, with
`NHF1_CPD_1h_XR_rep1` set to run both modes.

## The analysis: which mode to use for HeLa XR-seq

`analysis/sim_mode_check/README.md` is the full report. In short:

- **Question.** The only HeLa input available (SRR11147234) is from a
  different study. Is it a good enough copy-number proxy for the HeLa XR-seq
  samples (SRR17957010 CPD, SRR17957013 (6-4)PP), or is genome mode better?
- **Answer: input mode.**
  - The input follows HeLa-S3 copy number (Spearman 0.75 at 1 Mb).
  - It removes copy number from the real/sim ratio (partial R² ≈ 0, against
    0.14-0.17 with genome mode).
  - It agrees with the real reads far better (Spearman 0.79 / 0.96 against
    0.35 / 0.40).
- Restricting both modes to uniquely mappable sequence does not help with
  boquila 0.6.1, because of how boquila samples. Masked simulations are not
  recommended.

The report has the data, methods, tables, figures, caveats, and the scripts
to reproduce it.

## Relation to other branches

- **Based on `main`**, not on `v1.0`. It therefore does **not** have:
  - the per-sample `params` override (e.g. a different adapter for one
    sample);
  - the XR single-end trimming default `--discard-untrimmed -m 13 -M 35`.

  Both are on `v1.0`, and the HeLa pipeline run used in the analysis had
  them. To rerun those HeLa samples from scratch with this branch, merge
  `v1.0` first. Both branches edit `workflow/rules/common.smk`, so expect a
  small conflict there.
- The `analysis/` folder is meant to stay on this branch. If the mode feature
  is merged into `main`, merge the `workflow/` changes only.
