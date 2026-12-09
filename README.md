# `mapping` branch: recovering unmapped XR-seq reads

This branch exists for one task: **finding out why part of our in-house
XR-seq reads fail to align, and testing ways to recover them.** It is a
working branch for that question, not a release of the pipeline. Only the
steps up to an aligned BAM/BED are adjusted here. For general use
(installation, configuration, the full XR-seq / Damage-seq workflow) see the
README on `main`.

## Version

| | |
|---|---|
| Branched from | `main` at `028b10e` (2025-02-28), after v0.6.1, 4 commits before release **v0.9** |
| Compatible with | v0.9-era configs (same `meta` / `genome` layout), with this branch's own `config_initial.yaml` |
| Not included | the last v0.9 commits (RG headers in Bowtie2, 16 threads, env updates, config notebook), all of v1.0 (per-sample `params`, XR trimming default), and `simulation-mode` |

Rebase onto `main` (v0.9) before merging anything back.

## Why

XR-seq reads are short (about 20-30 nt) excised oligomers that carry the
damage site. The dipyrimidine lesion is usually 6-8 nt from the 3' end. A
polymerase copying across that site during library preparation can put in the
wrong base. A short read with a mismatch, or a read made of adapter or other
artefact sequence, is easily lost at alignment.

The branch tests these explanations:

| Hypothesis | What is tried | Where |
|---|---|---|
| Unmapped reads are artefacts (adapter dimers, repeated sequences) | Drop reads that exactly match FastQC "overrepresented sequences"; collapse identical reads | `filter_overrepresented`, `fastx_collapser_se_filtered` |
| TT read as CC at the lesion | Rewrite every TT to CC, one variant per TT, and realign the reads that were unmapped | `process_fasta_T2C` + `tt_to_cc_converter.py` |
| T read as C at the damage site only | T→C at positions -7 and -8 from the 3' end | `workflow/scripts/t2c_damsite.sh` |
| The bases at the damage site block alignment | Mask positions -7/-8 with `NN` and realign | `mask_positions` (in `fastq2bed.smk`) |
| The aligner is too strict for short reads | bowtie2 `--very-sensitive`; `bwa aln` with seed length, mismatch, gap and seed-mismatch options | `alignment.smk` |

Samples come from several polymerases (Taq, Q5, Kappa) and extraction
protocols (Hirt). Comparing mapping rates between them is part of the same
question.

## Active workflow

`Snakefile` includes `workflow/rules/fastq2bed_alt.smk`, not the standard
`fastq2bed.smk`. Its target is `results/XR/<sample>/<sample>_hg38.bam` for the
samples listed in `samples` in `Snakefile`. Currently these are the 8 `*HirtTaq`
libraries: CSB, DDB2, NHF1 and XPC, each UVB and UVC, 2 h.

```
resources/samples/<sample>.fastq.gz
  │ cutadapt_se                   adapter trimming
  │ fastqc_se_after_cutadapt  →  extract_overrepresented
  │ filter_overrepresented        drop reads equal to an overrepresented sequence
  │ fastx_collapser_se_filtered   collapse identical reads (FASTA)
  ▼
bowtie2_se_filtered  ──► aligned  _filt_cutadapt_se_hg38.bam
  │ --un
  ▼
unmapped reads
  │ process_fasta_T2C             every TT→CC variant + original
  ▼
bowtie2_se_T2C       ──► aligned  _T2C_cutadapt_se_hg38.bam
                                    │
merge_bams (filtered + T2C) ────────┘
  │ bam2bed_se_filtered           sort, index, samtools filter, bamtobed
  ▼
results/XR/<sample>/<sample>_hg38.{bam,bam.bai,bed}
```

Other target lines in `input_rule()` in `Snakefile` are commented out. Turn
them on for intermediate outputs (cutadapt / masked BAMs, FastQC of unmapped
reads, nucleotide tables).

## Rule files and scripts

| File | Role on this branch |
|---|---|
| `workflow/rules/fastq2bed_alt.smk` | **Active.** Filtering, collapsing, TT→CC rescue, merge (above). |
| `workflow/rules/fastq2bed.smk` | Standard mapping, plus the unmapped-read variants: `mask_positions`, `bowtie2_se_masked`, `process_fastq_T2C`, `filter_adapter_reads`, `*_unmapped` overrepresented filtering. Not included by `Snakefile`. Switch the `include:` to use it. |
| `workflow/rules/alignment.smk` | Aligner comparison: `bowtie2_se`, `bowtie2_se_sensitive`, `bwa_se`, `bwa_se_sensitive1-5` (`-l 15`, `-n 3`, `-e 0`, `-k 3`, all combined). Commented out in `Snakefile`. |
| `workflow/rules/fastqc.smk` | Adds FastQC after cutadapt and on unmapped reads. |
| `workflow/scripts/tt_to_cc_converter.py` | Writes one TT→CC variant per TT position, then the original read. |
| `workflow/scripts/t2c_damsite.sh` | FASTQ T→C at positions -7/-8 from the 3' end. |
| `workflow/scripts/combine_lane.sh` | SLURM array job: concatenates `L001` + `L002` R1 FASTQs per sample, then deletes the lane files. |
| `workflow/scripts/snakemake.sh` | SLURM job that runs `snakemake --profile config/slurm`. |

## Running

1. Put the raw lane files in `resources/samples/` and merge lanes:

   ```bash
   sbatch workflow/scripts/combine_lane.sh   # writes <sample>_R1.fastq.gz, deletes the lane files
   ```

   The rules read `resources/samples/<sample>.fastq.gz`. Rename the merged
   files if needed. Adjust `--array` in the script to the number of samples.
   The account, partition and log paths in it are hardcoded for our cluster.

2. Pick the samples in the `samples` list in `Snakefile`. Each one also needs
   an entry under `meta` in `config/config.yaml`; 41 in-house libraries are
   listed there. Samples have no `srr_id`; they are local files.

3. Run:

   ```bash
   sbatch workflow/scripts/snakemake.sh
   # or directly
   snakemake --use-conda --profile config/slurm
   ```

Configuration differences from `main`:

- `config/config_initial.yaml`: the XR adapter has the index in a different
  position (`...CCAGTCACNNNNNNATCTCG...`), and there is an extra
  `cutadapt_alt` key.
- Genome: GENCODE release 47.
- SLURM profile: submits with `--qos`.

## Caveats when reading the results

- **Collapsed reads lose their counts.** After `fastx_collapser` each
  sequence appears once, with its copy number in the read name (`id-count`).
  The BAM/BED files therefore count distinct sequences, not reads.
- **TT→CC creates several variants per read.** Each variant is aligned on its
  own. One original read can align more than once, at different positions,
  and the original sequence (already unmapped once) is aligned again. Unless
  only one alignment per read is kept, rescued reads can be counted twice.
- Reads that differ from an overrepresented sequence by one base are kept;
  only exact matches are removed.
- Some outputs are written to fixed paths, and `.ncbi/user-settings.mkfg` is
  committed here. Both are local to this branch and should not be merged
  as-is.

## Status

Experimental and not merged into `main`. Record here which rescue step is
kept, and the mapping rates before and after, once that is decided.
