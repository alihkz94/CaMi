# Changelog

Notable changes to CaMi. Versioning is semantic, and about reproducibility:
**MAJOR** results can change, **MINOR** new capability with the same numbers,
**PATCH** documentation and resources only.

---

## 1.3.0 — 2026-12-14 — Contigs mode

### Added

- QUAST and Prodigal after the contig screen (`16_quast/`), on all contigs and
  on the non-host contigs of each unit. Coding density of the non-host contigs
  tracks the share Kraken 2 and Kaiju support as microbial, so it tells host-like
  from microbial sequence without a database. `--run_quast false` leaves the step
  out; `--quast_min_contig` sets the shortest contig QUAST counts.

- `--mode contigs`: MEGAHIT assembly of each sample, a contig screen that labels
  every contig host, human or non-host, and one summary table for the run
  (`13_megahit/`, `14_contig_screen/`, `15_contig_summary/`). `--mode reads`
  is the default and is unchanged. See `docs/methods.md` section 10.
- `--assembly_reads trimmed|nonhost`: assemble every trimmed read (default), or
  remove host and human reads first.
- `--coassembly_groups FILE` (sample,group): one co-assembly per group, beside
  or instead of (`--per_sample_assembly false`) the per-sample assemblies.
- MEGAHIT retries continue from the last finished k (`--megahit_checkpoint_dir`).
- `cami-assemble` image (MEGAHIT 1.2.9, minimap2 2.31, QUAST 5.3.0, Prodigal 2.6.3).
- `mpi_bremen_share` site profile, for data on a shared file system.

### Fixed

- An `--input` directory no longer reports every paired read-2 file as
  unrecognized; only read-2 files without a read 1 are reported.

### Documentation

- Poly-G trimming (since 1.1.0) is stated in the README, `docs/output.md`,
  `docs/usage.md` and `docs/methods.md` section 8.
- The confidence result in the README and `docs/methods.md` section 3 is qualified
  by the 1.1.0 re-measurement; `--kraken_confidence` is listed in `docs/usage.md`.
- Kaiju is documented as on by default (`--run_kaiju false` turns it off).
- `docs/statistics.md` uses the pipeline's `--stats_*` option names.
- `containers/README.md` counts the images (seven with `cami-assemble`).
- Kaiju's host noise is documented (`docs/methods.md` section 5): the pilot
  figure (Kaiju 3,249 vs Kraken 2 210 bacterial pairs) is no longer presented as
  microbial signal, and Kaiju-only detections are reported separately in
  section 9 and the README.

### Does this move any number?

No. The reads mode runs the same steps with the same settings.

With a container profile, the new image tag (1.3.0) changes every task's
cache key, so `-resume` of a run started with 1.2.0 or earlier repeats the
finished tasks. Runs from a conda environment are not affected.

---

## 1.2.0 — 2026-10-05 — Kaiju detections in the confirmation

### Changed

- `--run_confirm` also takes every genus and species that Kaiju detects under the
  same rule. A Kaiju-only detection is checked by Kraken 2 and BLAST on Kaiju's
  reads and gets a tier like any other.
- `confirmation_long.tsv` gains `detected_by`, `kaiju_reads`,
  `kaiju_rel_abundance` and the `kraken_*` leg columns; `summary.tsv` gains
  `detected_by` and `kraken_status`; `<sample>.draw.tsv` gains `origin`.
- A Kaiju species counts only when its reads also count for a genus, so species
  shares cannot exceed 100% (NCBI placeholders without a genus are not units).

### Does this move any number?

No existing verdict changes. The confirmation table gains rows for Kaiju-only
detections.

---

## 1.1.0 — 2026-09-30 — Trimming and confirmation of detections

### Added

- `--run_confirm`: every genus and species that Kraken 2 detects is checked by
  Kaiju and by BLAST against nt, and labelled triple, double or single confirmed.
  Results in `12_confirmation/`. Needs `--blast_db` and `--confirm_taxdump`.
  Off by default. See `docs/methods.md`, section 9.
- `cami-confirm` image (BLAST+ 2.17.0, Python).

### Changed

- fastp is given the adapter sequences (`--adapter_r1`, `--adapter_r2`; TruSeq by
  default), trims poly-G, drops reads shorter than `--min_read_len` (50 bp) and
  applies its low-complexity filter.
- `docs/methods.md`: adapter trimming (section 8) and the classifier noise floor
  re-measured after trimming with a multi-assembly host reference (section 3).

### Does this move any number?

Yes, for the trimming change: adapter dimers and poly-G reads that were assigned
to bacteria are removed. Rerun `SUBSAMPLE_TRIM` and everything after it.
`--run_confirm` adds output and changes no existing number.

---

## 1.0.1 — 2026-09-02

### Fixed

- A submission rejected by the scheduler is now retried instead of being treated
  as a failed sample. Nextflow retries failed submissions only when the error
  text matches `executor.retry.reason`, which defaults to `Socket timed out`; any
  other wording fell through to the per-process `errorStrategy` and was ignored.
  Because the affected tasks never ran, everything downstream of them waited on
  inputs that could never arrive and the run deadlocked while still holding its
  allocation. `conf/base.config` now sets a broader `reason` pattern covering the
  common transient failures for Slurm, SGE and LSF.
- `errorStrategy` for the per-sample processes now distinguishes a task that ran
  and failed from one that never started. Only the former is eligible to be
  dropped; a task with no exit status always retries.

---

## 1.0.0 — 2026-08-21

First release. Recovers the incidental microbial fraction from host whole-genome
sequencing and tests it against cancer status.

### Pipeline

- Eight profiling steps: adapter and quality trimming (fastp), host removal
  (BWA-MEM2), human removal (minimap2), deduplication, then Kraken 2, Bracken and
  Kaiju, with a per-sample QC gate.
- `--step STATS`: count aggregation with an integrity gate, within-individual
  tumour/host pairing, and an exact paired permutation test with a Wilcoxon
  cross-check and Benjamini–Hochberg correction.

### Input

Three routes, and only the last one downloads anything.

- `--input samples.csv` — a samplesheet: `sample,fastq_1,fastq_2`, plus the
  optional `individual,tissue,disease_status,dna_prep` columns that build the
  paired design for `--step STATS`.
- `--input /path/to/dir` — a directory of paired FASTQ, matched by file name
  (`<name>_R1_001`, `<name>_R1` or `<name>_1`, `.fastq.gz` or `.fq.gz`).
- ENA manifests, for reproducing a published study. See
  [scripts/download/](scripts/download/README.md).

`--sample_code_scheme` decides whether a sample name is parsed for a design.
It is off by default outside the ENA route, so one cohort's naming convention is
never applied to another's.

### Portability

- Five container images on `ghcr.io/alihkz94/cami-*`, plus a conda profile.
- Executors `local`, `slurm`, `sge`, `lsf`; engines `singularity`, `apptainer`,
  `docker`, `podman`.
- `--container_dir` to run from prebuilt images with no registry access.
- Site settings live in `conf/site/`; the defaults are portable.

### Calibration

Three defaults were measured rather than inherited, and each changed the
bacterial count by more than tenfold. Full evidence in
[docs/methods.md](docs/methods.md).

- Host reads are filtered on alignment coverage and identity, never on MAPQ.
- Kraken 2 runs at `--confidence 0`, chosen against a measured false-positive
  floor from pure host DNA.
- `Homo sapiens` calls are a database artifact, not contamination.

### Testing

83 unit tests covering the statistics against brute-force ground truth and the
sample-name parser against every edge case. CI lints every Nextflow file,
resolves every profile, checks that the two environment files agree, and
resolves all three input routes against real files.

### Images

`ghcr.io/alihkz94/cami-{fetch,qc,align,classify,stats}:1.0.0`.
Digests: [containers/README.md](containers/README.md).
