# Simulation mode check (archived analysis)

One-off analysis, not part of the pipeline. Question: for the HeLa XR-seq samples
(`HeLa_CPD_1h_XR` SRR17957010, `HeLa_64PP_30min_XR` SRR17957013), should the
simulation use the **genome (ron)** mode or the **input** mode, given that the
input (SRR11147234, HeLa DNA-seq) comes from a different study?

**Decision: input mode** (the pipeline's normal, unmasked input simulation).

## What was compared

Four simulations per sample, all restricted to chr1-22 + chrX:

- `ron (current)`: pipeline genome-mode simulation
- `input (current)`: pipeline input-mode simulation
- `ron masked`, `input masked`: same, limited to Umap k24 uniquely mappable regions

Per 100 kb and 1 Mb bin, `log2(real / sim)` was regressed on ENCODE HeLa-S3 copy
number (HAIB array, bedLogR), Umap k24 mappability, HeLa-S3 Repli-seq replication
timing (UW, lifted to hg38) and GC. Also checked: TS/NTS strand ratio over genes
and read composition (k-mer TVD) vs the real reads.

## Main results (1 Mb bins)

| sample | mode | Spearman real vs sim | partial R² CN | beta CN |
|---|---|---|---|---|
| CPD | ron | 0.35 | 0.14 | 1.95 |
| CPD | input | 0.79 | 0.00 | 0.02 |
| 64PP | ron | 0.40 | 0.17 | 2.05 |
| 64PP | input | 0.96 | 0.00 | 0.09 |

- Input mode removes the copy-number signal; ron mode leaves it fully in the ratio.
- Input coverage tracks ENCODE HeLa-S3 copy number (Spearman 0.75), so the
  other-study input is a valid HeLa CN proxy. Its replication-timing signal is
  small (partial R² 0.014); acceptable, since the XR cells were also asynchronous.
- A mappability residual (slope ~1-2) remains in every mode.
- Masked variants are worse, due to boquila sampling quirks (ron samples locally
  within one region at a time; input picks pool pieces uniformly, not by length).

Full tables: `report/`. Figures: `figs/`.

## Reproducing

Scripts in `scripts/` run in order `01` to `07` and use absolute paths to the
original run (`ROOT=` at the top of each). They expect the finished pipeline
outputs for the two samples, a separate conda env in `env/` (bedtools, boquila
0.6.1, bowtie2, pandas, statsmodels, matplotlib) and these files in `downloads/`
(fetched by hand, not by the scripts):

- `k24.umap.bed.gz`: Umap k24 hg38 mappability (Hoffman lab)
- `wgEncodeHaibGenotypeHelas3RegionsRep2.bedLogR.gz`: ENCODE HAIB HeLa-S3 CN (hg19)
- `wgEncodeUwRepliSeqHelas3WaveSignalRep1.bigWig`: ENCODE UW HeLa-S3 Repli-seq (hg19)
- `hg19ToHg38.over.chain.gz`: UCSC liftOver chain

`work/` (~45 GB of intermediates) was not kept.
