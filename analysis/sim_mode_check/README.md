# Simulation mode check: genome (ron) vs input for HeLa XR-seq

Archived one-off analysis, kept on the `simulation-mode` branch only. It is not part
of the pipeline and is not meant to be merged into `main`.

**Question.** XR-seq results are normalised by simulated reads. The pipeline can
simulate in two ways:

- **genome mode (ron file):** draws reads from the reference genome. No copy-number
  or mappability bias, but it also does not model them.
- **input mode:** draws reads from an input DNA-seq library, so the simulation
  carries the same copy-number and coverage biases as the cells.

The only HeLa input available, SRR11147234, comes from a different study
(PRJNA608124, our 2022 replication-domain study). So: does this input describe
these cells well enough, and if not, which mode is better?

**Decision: input mode** (the pipeline's normal, unmasked input simulation).

**Contents**

1. [Data](#1-data)
2. [Methods](#2-methods)
3. [Results](#3-results)
4. [Conclusion](#4-conclusion)
5. [Caveats](#5-caveats)
6. [Reproducing](#6-reproducing)
7. [Files](#7-files)

## 1. Data

| | Accession | Description |
|---|---|---|
| XR-seq, CPD | SRR17957010 (PRJNA804872) | `HeLa_CPD_1h_XR`, HeLa-S3, UV 20 J/m², 1 h; NovaSeq 6000, single-end |
| XR-seq, (6-4)PP | SRR17957013 (PRJNA804872) | `HeLa_64PP_30min_XR`, HeLa-S3, 30 min; NovaSeq 6000, single-end |
| Input | SRR11147234 (PRJNA608124) | HeLa-S3 DNA-seq, asynchronous; HiSeq X Ten, paired-end, 148.8 M read pairs; public 2021-07-04 |

Covariate tracks:

| Track | Source | Build | File |
|---|---|---|---|
| Mappability | Umap k24 (Hoffman lab) | hg38 | `k24.umap.bed.gz` |
| Copy number | ENCODE HAIB HeLa-S3 genotyping array, logR | hg19, lifted to hg38 | `wgEncodeHaibGenotypeHelas3RegionsRep2.bedLogR.gz` |
| Replication timing | ENCODE UW HeLa-S3 Repli-seq, wave signal | hg19, lifted to hg38 | `wgEncodeUwRepliSeqHelas3WaveSignalRep1.bigWig` |
| GC | computed from the genome | hg38 | |
| Genes (TS/NTS) | GENCODE v35, protein-coding, 25-300 kb | hg38 | |

URLs and checksums are in `scripts/00_setup.sh`.

### Pipeline outputs used

Real and simulated reads come from a full pipeline run with this sample config
(genome: GENCODE release 49, GRCh38.p14):

```yaml
HeLa_CPD_1h_XR:            # HeLa_64PP_30min_XR is the same with SRR17957013 / 64PP
  srr_id: "SRR17957010"
  method: "XR"
  layout: "single"
  product: "CPD"
  params:                  # 150 nt reads: short adapter
    adaptor_se: "-a TGGAATTCTCGGGTGCCAAGG"
  simulation:
    enabled: True
    modes: ["input", "genome"]
    input: {name: "SRR11147234", layout: "paired"}
```

with XR single-end trimming `cutadapt --discard-untrimmed -m 13 -M 35` (now the
default on branch `v1.0`), and boquila 0.6.1 `--seed 1 --kmer 2` for both
simulation modes.

| File | Label in this report |
|---|---|
| `results/XR/{s}/{s}_hg38_sorted_chr.bed` | real |
| `results/XR/{s}/{s}_hg38_XR_sim.bed` | input (current) |
| `results/XR/{s}/{s}_hg38_XR_sim_noinput.bed` | ron (current) |
| `results/input/SRR11147234/SRR11147234_hg38_pe.bed` | input_raw |

## 2. Methods

All counts are restricted to chr1-22 and chrX. Steps match the scripts in `scripts/`.

**Mappability mask (01).** Umap k24 uniquely mappable regions on those chromosomes,
keeping regions of at least 47 bp: 3,883,779 regions, 2.43 Gb.

**Masked simulations (01, 02).** These test whether limiting both modes to uniquely
mappable sequence removes the mappability bias.

- *Template:* real reads lying fully inside the mask (CPD 22.98 M of 23.39 M reads;
  64PP 24.34 M of 25.00 M).
- *ron masked:* boquila `--regions` with the mask as the ron file.
- *input masked:* boquila `--inseq` with input fragments clipped to the mask,
  keeping pieces of at least 47 bp. Simulated reads are realigned with bowtie2 and
  no MAPQ filter, so the read count is unchanged.

Two boquila 0.6.1 details shaped the masked setup:

- A ron region must be longer than 2× the read length. Otherwise it panics with
  "cannot sample empty range".
- Read starts are drawn from `[start + len, end - len)`.

So the mask keeps regions of at least 47 bp, and the ron start is moved 26 bp left
(the modal read length) to undo the skipped left edge. Each ron region is then at
least 73 bp, more than 2 × 36 nt (the longest read). A test with 36 nt reads on
47-50 bp regions ran without errors and kept every read inside the mask.

**Covariates per bin (03).** For each 1 Mb and 100 kb bin:

- mappable bp, from the mask;
- GC fraction of non-N bases, and N fraction;
- mean CN logR, with the hg19 array segments split into 10 kb pieces before liftOver;
- mean RT wave.

**Counts (04).** Read midpoints per 100 kb bin, summed to 1 Mb where needed.

**Bin filter (05).** Bins are kept if mappable fraction ≥ 0.5, N fraction < 0.1, and
CN, RT and GC are all available. This keeps 2,426 bins at 1 Mb and 23,943 at 100 kb.

**Test 1: is the input a valid HeLa CN proxy? (05)** Input density per bin is
`log2((count / total) / (mappable bp / total mappable bp))`. It is compared with
ENCODE CN and RT by Spearman and Pearson correlation. Pearson is also reported
without bins of density < 2⁻³ (near-empty bins: centromeres, gaps, rDNA).

**Test 2: what is left in real/sim? (05)** Per bin,
`y = log2(((real + 1) / Σ real) / ((sim + 1) / Σ sim))`. A good simulation should
leave no copy-number or mappability signal in `y`. The model is

```
y ~ cn + lmap + gc + gc² + rt        (OLS; lmap = log2 mappable fraction)
```

Reported values:

- full R²;
- partial R² of each covariate: `(R²_full - R²_without) / (1 - R²_without)`;
- slopes (beta);
- residual SD;
- Spearman correlation of real vs sim counts, and of `y` with each covariate.

**TS/NTS (06).** Reads on the transcribed vs non-transcribed strand of 9,598
protein-coding genes. TS means the read strand is opposite to the gene strand. A
simulation should give about 1. The real CPD value shows the expected
transcription-coupled repair.

**Composition (07).** Per-position mono- and dinucleotide frequencies of 26 nt
reads (first 3 M), compared with the masked real-read template by total
variation distance (TVD) summed over positions. Also reported: the pyrimidine-dimer
frequency (TT+TC+CT+CC) at the template's peak position.

## 3. Results

### 3.1 Input as a HeLa copy-number proxy

Input coverage follows the ENCODE HeLa-S3 copy-number profile across the genome:

![input vs CN along genome](figs/input_vs_cn_genome.png)

![input validity 1 Mb](figs/input_validity_1000000.png)

1 Mb bins:

| track | spearman_vs_CN | spearman_vs_RT | pearson_vs_CN | pearson_vs_CN_trim | n_bins | n_dropped_trim | R2_all | pR2_cn | pR2_lmap | pR2_rt | pR2_gc | beta_cn | beta_lmap | beta_rt | resid_sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| input_raw | 0.7504 | 0.3306 | 0.4047 | 0.8012 | 2426 | 22 | 0.1813 | 0.1695 | 0.0100 | 0.0143 | 0.0009 | 2.2431 | 0.6877 | 0.0057 | 0.7270 |
| input_masked | 0.7293 | 0.3152 | 0.4022 | 0.7743 | 2426 | 22 | 0.1743 | 0.1645 | 0.0001 | 0.0148 | 0.0028 | 2.2431 | 0.0773 | 0.0059 | 0.7401 |

100 kb bins:

| track | spearman_vs_CN | spearman_vs_RT | pearson_vs_CN | pearson_vs_CN_trim | n_bins | n_dropped_trim | R2_all | pR2_cn | pR2_lmap | pR2_rt | pR2_gc | beta_cn | beta_lmap | beta_rt | resid_sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| input_raw | 0.7282 | 0.3325 | 0.1929 | 0.8057 | 23943 | 713 | 0.0441 | 0.0390 | 0.0011 | 0.0045 | 0.0045 | 2.0020 | 0.4485 | 0.0058 | 1.5377 |
| input_masked | 0.6777 | 0.2983 | 0.1933 | 0.7476 | 23943 | 714 | 0.0460 | 0.0386 | 0.0007 | 0.0044 | 0.0064 | 1.9996 | -0.3616 | 0.0058 | 1.5442 |

- Spearman 0.75 with CN at 1 Mb. Pearson is 0.40 on all bins and 0.80 without the
  22 near-empty bins, so the low raw Pearson comes from a few outlier bins, not a
  poor fit.
- Copy number is the main structure in the input (partial R² 0.17, slope 2.2).
  Replication-timing signal is small (partial R² 0.014). The input cells were
  asynchronous, like the XR cells, so this small RT component is appropriate.

### 3.2 Real/sim ratio by mode

1 Mb bins:

| sample | mode | spearman_real_sim | spearman_ratio_CN | spearman_ratio_RT | spearman_ratio_GC | spearman_ratio_map | R2_all | pR2_cn | pR2_lmap | pR2_rt | pR2_gc | beta_cn | beta_lmap | beta_rt | resid_sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CPD_1h | ron (current) | 0.3538 | 0.4904 | 0.6864 | 0.3793 | -0.2271 | 0.3626 | 0.1393 | 0.0852 | 0.2504 | 0.0056 | 1.9538 | 2.0427 | 0.0266 | 0.7111 |
| CPD_1h | input (current) | 0.7855 | 0.0650 | 0.8921 | 0.4703 | -0.3496 | 0.4415 | 0.0000 | 0.0470 | 0.3945 | 0.0081 | 0.0188 | 0.9040 | 0.0226 | 0.4326 |
| CPD_1h | ron masked | -0.2216 | 0.4778 | 0.7441 | 0.4718 | -0.3285 | 0.3839 | 0.1473 | 0.0445 | 0.2601 | 0.0038 | 2.0051 | 1.4353 | 0.0271 | 0.7063 |
| CPD_1h | input masked | 0.7719 | -0.0114 | 0.8110 | 0.3801 | -0.1644 | 0.5625 | 0.0053 | 0.1624 | 0.5081 | 0.0095 | -0.1628 | 1.3563 | 0.0215 | 0.3272 |
| 64PP_30min | ron (current) | 0.4037 | 0.6820 | 0.2666 | 0.2115 | 0.0504 | 0.2432 | 0.1658 | 0.0982 | 0.0420 | 0.0003 | 2.0507 | 2.0922 | 0.0091 | 0.6734 |
| 64PP_30min | input (current) | 0.9610 | 0.1020 | 0.3903 | 0.2068 | 0.2101 | 0.0958 | 0.0012 | 0.0711 | 0.0421 | 0.0010 | 0.0926 | 1.0136 | 0.0053 | 0.3890 |
| 64PP_30min | ron masked | -0.0279 | 0.6415 | 0.4263 | 0.4899 | -0.1425 | 0.2591 | 0.1700 | 0.0627 | 0.0408 | 0.0198 | 2.0714 | 1.6317 | 0.0090 | 0.6701 |
| 64PP_30min | input masked | 0.9007 | -0.0704 | 0.1504 | 0.0879 | 0.4777 | 0.2451 | 0.0028 | 0.2279 | 0.0526 | 0.0033 | -0.1021 | 1.4384 | 0.0043 | 0.2812 |

100 kb bins:

| sample | mode | spearman_real_sim | spearman_ratio_CN | spearman_ratio_RT | spearman_ratio_GC | spearman_ratio_map | R2_all | pR2_cn | pR2_lmap | pR2_rt | pR2_gc | beta_cn | beta_lmap | beta_rt | resid_sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CPD_1h | ron (current) | 0.2296 | 0.3962 | 0.6803 | 0.3244 | -0.0787 | 0.1435 | 0.0345 | 0.0290 | 0.1066 | 0.0093 | 1.7500 | 2.2040 | 0.0279 | 1.4337 |
| CPD_1h | input (current) | 0.7012 | 0.0355 | 0.7785 | 0.3215 | -0.1203 | 0.1925 | 0.0000 | 0.0308 | 0.1780 | 0.0111 | 0.0029 | 1.4589 | 0.0241 | 0.9194 |
| CPD_1h | ron masked | -0.0721 | 0.3909 | 0.7223 | 0.3959 | -0.1729 | 0.1505 | 0.0365 | 0.0164 | 0.1103 | 0.0073 | 1.8011 | 1.6455 | 0.0284 | 1.4320 |
| CPD_1h | input masked | 0.6435 | -0.0153 | 0.6846 | 0.2506 | 0.0542 | 0.3092 | 0.0011 | 0.1148 | 0.2679 | 0.0106 | -0.1484 | 2.1903 | 0.0233 | 0.6836 |
| 64PP_30min | ron (current) | 0.4086 | 0.6392 | 0.2833 | 0.2395 | 0.1613 | 0.0714 | 0.0380 | 0.0306 | 0.0143 | 0.0041 | 1.8283 | 2.2488 | 0.0096 | 1.4234 |
| 64PP_30min | input (current) | 0.9302 | 0.0618 | 0.3279 | 0.1789 | 0.3634 | 0.0438 | 0.0001 | 0.0358 | 0.0133 | 0.0042 | 0.0587 | 1.5556 | 0.0059 | 0.9073 |
| 64PP_30min | ron masked | 0.0956 | 0.5832 | 0.4047 | 0.5021 | -0.0068 | 0.0720 | 0.0388 | 0.0217 | 0.0131 | 0.0045 | 1.8430 | 1.8824 | 0.0092 | 1.4206 |
| 64PP_30min | input masked | 0.8098 | -0.0580 | 0.1051 | 0.0737 | 0.5634 | 0.1426 | 0.0006 | 0.1374 | 0.0208 | 0.0011 | -0.1035 | 2.2569 | 0.0052 | 0.6358 |

![CPD 1 Mb](figs/HeLa_CPD_1h_XR_ratio_vs_covariates_1000000.png)

![64PP 1 Mb](figs/HeLa_64PP_30min_XR_ratio_vs_covariates_1000000.png)

The 100 kb versions are `figs/*_ratio_vs_covariates_100000.png` and
`figs/input_validity_100000.png`.

**Copy number.**
- Input mode removes it: partial R² ≈ 0.000-0.005, slope ≈ 0 (-0.16 to 0.09).
- ron mode leaves all of it in the ratio: partial R² 0.14-0.17, slope ≈ 2. Every
  copy-number step in HeLa shows up as a step in the normalised XR signal.

**Agreement with real data.** Spearman real vs sim at 1 Mb:
- input: 0.79 (CPD) and 0.96 (64PP);
- ron: 0.35 and 0.40.

**Replication timing.** The ratio still correlates with RT in every mode, strongest
for CPD (input ρ = 0.89). This is biology, not a simulation bias: CPD repair is
faster in early-replicating, open chromatin. The input carries almost no RT signal
of its own (3.1), so it does not remove this.

**Mappability.** A residual remains in every mode (slope on log2 mappable fraction
≈ 0.9-2.3). Masking does not remove it:
- input masked: partial R² 0.16-0.23 at 1 Mb, higher than unmasked input;
- ron masked: real vs sim Spearman drops to -0.22 / -0.03.

The masked failures come from how boquila samples (see 3.4), not from the mask.

**Realignment of the input-masked simulation.** MAPQ < 20 for 6.27% (CPD) and
6.14% (64PP) of reads. bowtie2: 100% aligned, about 76% uniquely.

### 3.3 Strand (TS/NTS)

| sample | track | TS | NTS | TS_over_NTS |
|---|---|---|---|---|
| CPD_1h | real | 5120575 | 3810473 | 1.3438 |
| CPD_1h | real_masked | 5037104 | 3746818 | 1.3444 |
| CPD_1h | sim_input | 3398282 | 3531922 | 0.9622 |
| CPD_1h | sim_ron | 2983244 | 3111190 | 0.9589 |
| CPD_1h | sim_ronmask | 3266840 | 3269466 | 0.9992 |
| CPD_1h | sim_inputmask | 3362172 | 3512512 | 0.9572 |
| 64PP_30min | real | 3955572 | 3869273 | 1.0223 |
| 64PP_30min | real_masked | 3855545 | 3761973 | 1.0249 |
| 64PP_30min | sim_input | 3804212 | 3639103 | 1.0454 |
| 64PP_30min | sim_ron | 3321477 | 3193196 | 1.0402 |
| 64PP_30min | sim_ronmask | 3464131 | 3457322 | 1.0020 |
| 64PP_30min | sim_inputmask | 3682099 | 3559437 | 1.0345 |

- Real CPD shows transcription-coupled repair (TS/NTS 1.34). Real 64PP does not
  (1.02), as expected for (6-4)PP.
- All simulations sit near 1 (0.96-1.05), so normalisation does not create or
  remove strand asymmetry.
- ron masked is exactly 1.00 because it samples locally within single regions
  (3.4).

### 3.4 Sequence composition

| sample | track | n26 | TVD_mono_sum | TVD_di_sum | pyrdimer_at_peak_pos | peak_pos(1-based) |
|---|---|---|---|---|---|---|
| CPD_1h | template_masked | 3000000 | 0.0000 | 0.0000 | 0.7490 | 20 |
| CPD_1h | ron masked | 3000000 | 0.5214 | 0.8089 | 0.6918 | 20 |
| CPD_1h | input masked | 3000000 | 0.8269 | 1.1448 | 0.6848 | 20 |
| CPD_1h | ron (current) | 3000000 | 0.8413 | 1.1710 | 0.6850 | 20 |
| CPD_1h | input (current) | 3000000 | 0.8080 | 1.1382 | 0.6882 | 20 |
| 64PP_30min | template_masked | 3000000 | 0.0000 | 0.0000 | 0.7382 | 19 |
| 64PP_30min | ron masked | 3000000 | 0.4013 | 0.6541 | 0.6890 | 19 |
| 64PP_30min | input masked | 3000000 | 0.4396 | 0.7106 | 0.6967 | 19 |
| 64PP_30min | ron (current) | 3000000 | 0.4440 | 0.7354 | 0.6983 | 19 |
| 64PP_30min | input (current) | 3000000 | 0.4380 | 0.7252 | 0.6993 | 19 |

- ron masked matches the template best (lowest TVD), so the masked ron failure is
  not a k-mer-matching problem.
- The cause is how boquila 0.6.1 samples:
  - **ron mode** picks one region (weighted by length), then draws every candidate
    for a read inside that region. With 3.9 M short mask regions, each read comes
    from a very local pool, which distorts the large-scale distribution.
  - **input mode** picks pool sequences uniformly with `choose()`, not by length,
    so clipping input fragments into pieces of unequal length biases where reads
    come from.
- Current (unmasked) sims are compared with the masked template, so their TVD
  includes the small mask-vs-unmasked difference.

## 4. Conclusion

Use **input mode** with SRR11147234 for these HeLa XR-seq samples.

- The other-study input matches HeLa-S3 copy number (Spearman 0.75; Pearson 0.80
  without near-empty bins).
- It removes the copy-number signal from real/sim (partial R² ≈ 0 vs 0.14-0.17
  for ron).
- It tracks the real data far better (Spearman 0.79/0.96 vs 0.35/0.40).
- Its own replication-timing signal is small, as expected for asynchronous cells.

A mappability residual remains in all modes. Masking does not fix it with boquila
0.6.1, so masked simulations are not recommended.

## 5. Caveats

- n = 1 per damage type.
- ENA titles SRR17957010 "ATL-XR"; confirm the library type before reuse.
- The CN and RT tracks are hg19 ENCODE data lifted to hg38, from HeLa-S3 cells
  other than both the XR and the input cells.
- The input is from a different study and sequencing run (HiSeq X Ten,
  paired-end). It fits here, but that has to be checked again for other cell
  lines or inputs.
- The pipeline run that produced the real and simulated reads used a local,
  uncommitted working copy of the pipeline (on `main` at `9fb2ef4`). The trimming
  settings and per-sample `params` override it used are published on `v1.0`.

## 6. Reproducing

Requirements:
- the finished pipeline run above, under `$ROOT/results` and `$ROOT/resources`
  (genome, Bowtie2 index);
- the pipeline's simulation conda env (`$PRE`, see `01_prep.sh`);
- SLURM.

Disk: about 45 GB in `work/`, most of it the masked input pool FASTA.

```bash
cd analysis/sim_mode_check
export ROOT=/path/to/xr-ds-seq-snakemake          # default: the original location
scripts/00_setup.sh                               # env (pinned versions) + downloads, md5-checked
scripts/run_all.sh                                # 01-07 as a SLURM chain (SBATCH_ARGS to override account/partition)
```

| Step | Script | Resources (original run) | Output |
|---|---|---|---|
| 00 | `00_setup.sh` | login node | `env/`, `downloads/` |
| 01 | `01_prep.sh` | 4 CPU, 48 GB | mask, masked ron, masked input pool, templates |
| 02 | `02_sim.sh <sample> <ron\|input>` | 16 CPU, 96 GB, ×4 | masked simulations |
| 03 | `03_covariates.sh` | 2 CPU, 16 GB | per-bin covariates |
| 04 | `04_count.sh` | 1 CPU, 16 GB | `work/counts/` |
| 05 | `05_analyze.py` | 2 CPU, 32 GB | `report/input_validity_*`, `report/mode_stats_*`, `figs/` |
| 06 | `06_tsnts.sh` | 2 CPU, 32 GB | `report/tsnts.tsv` |
| 07 | `07_composition.py` | 1 CPU, 8 GB | `report/composition.tsv` |

**Rerun only the tables and figures of step 05.** The per-bin counts and covariates
are saved in `data/`:

```bash
mkdir -p work && cp -r data/. work/
env/bin/python scripts/05_analyze.py
```

This reran on 2026-12-09 and reproduced `mode_stats_*.tsv` byte for byte. Steps 06
and 07 need the full read files, so they need the full chain.

**Versions.**

| Env | Packages |
|---|---|
| analysis (`env/`) | Python 3.11.18, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1, statsmodels 0.15.0, matplotlib 3.11.2, bedtools 2.31.1, ucsc-liftover 502, ucsc-bigwigtobedgraph 502 |
| pipeline simulation (`$PRE`) | boquila 0.6.1, bowtie2 2.5.4, samtools 1.22.1, bedtools 2.31.1 |

`bed2fa.py` replaces `bedtools getfasta -s`, which was too slow for the 46 GB input
pool. It keeps the genome in memory and gives byte-identical output (checked with
`cmp`).

## 7. Files

```
README.md            this report
scripts/             00-07, run_all.sh, bed2fa.py
report/              result tables (TSV)
figs/                figures
data/                per-bin counts (counts/), covariates, bins, chrom lists, gene set, bowtie2 logs
logs/                logs of the final run of each step
```

Not kept: `work/` (about 43 GB of intermediates), `env/` and `downloads/`. All
three are rebuilt by the scripts.
