<p align="center">
  <img src="logo.png" alt="CaMi" width="200">
</p>

<h1 align="center">CaMi — Cancer&ndash;Microbiome interaction</h1>

<p align="center">
  <a href="https://github.com/alihkz94/CaMi/actions/workflows/ci.yml"><img src="https://github.com/alihkz94/CaMi/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/alihkz94/CaMi/actions/workflows/containers.yml"><img src="https://github.com/alihkz94/CaMi/actions/workflows/containers.yml/badge.svg" alt="Containers"></a>
  <a href="https://www.nextflow.io/"><img src="https://img.shields.io/badge/nextflow-%E2%89%A524.04-brightgreen" alt="Nextflow"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
</p>
CaMi recovers the microbial reads that come incidentally with host genome
sequencing, and compares them between tumour and matched healthy tissue from the
same animal.

Developed on the transmissible cancer of the common cockle *Cerastoderma edule*
(ENA study PRJEB58149, 563 runs). Nothing in the pipeline is specific to cockles
— it works for any host and any disease.

## What it does

```
raw reads
   |
   |  01  trim adapters, poly-G and low quality bases    fastp
   |  02  remove host reads                              BWA-MEM2 + coverage/identity filter
   |  03  remove human reads                             minimap2 + coverage/identity filter
   |  04  remove duplicates          -> MICROBIAL READ SET
   |
   |  05  assign taxonomy from nucleotide k-mers         Kraken 2
   |  06  estimate abundance                             Bracken
   |  07  assign taxonomy from protein sequence          Kaiju
   |  08  combine every sample, run the QC gate
   |  12  confirm every detection by Kaiju and BLAST    optional, --run_confirm
   |
   |  09  tidy count tables
   |  10  derive the within-individual tumour/host pairs
   |  11  exact paired differential abundance            permutation + Wilcoxon + BH
   v
results/
```

This is the reads mode, the default. `--mode contigs` assembles each sample
instead:

```
raw reads
   |  01  trim, as above
   |  13  assemble each sample                         MEGAHIT
   |  14  label each contig host, human or non-host    minimap2 + coverage/identity filter
   |  16  assembly statistics and genes                QUAST + Prodigal
   v  15  one table for the run
```

By default the contigs mode assembles every trimmed read, host included;
`--assembly_reads nonhost` removes host and human reads first (steps 02 and 03).
See [docs/methods.md](docs/methods.md#10-the-contigs-mode---mode-contigs) for
what each choice costs and recovers.

The microbial fraction is under 1 % of the reads, so small changes to a filter
change the answer. The thresholds were calibrated against a false-positive floor
— see [docs/methods.md](docs/methods.md) before changing them.

## Quick start

Point it at the FASTQ you already have:

```bash
nextflow run alihkz94/CaMi \
    -profile singularity,slurm \
    --input /path/to/fastq \
    --dataRoot /path/to/cohort \
    --kraken_db /path/to/kraken2/standard_16gb \
    --run_kaiju false \
    --step all -resume
```

`--input` takes a directory of paired FASTQ, or a samplesheet:

```csv
sample,fastq_1,fastq_2,individual,tissue,disease_status,dna_prep
T01,/data/T01_R1.fastq.gz,/data/T01_R2.fastq.gz,animal_01,haemolymph,tumor,native
H01,/data/H01_R1.fastq.gz,/data/H01_R2.fastq.gz,animal_01,foot,matched host,native
```

The first three columns run the profiling. The last four build the paired
tumour-vs-host design for `--step STATS`; leave them out and everything else
still runs.

**Nothing is downloaded.** If your reads come from ENA instead, fetch them once
with [scripts/download/](scripts/download/README.md) and CaMi picks them up from
the manifests without `--input`.

You need Nextflow and a container engine; the images are pulled automatically.
`-resume` continues an interrupted run without repeating finished work.

Full details: [docs/usage.md](docs/usage.md).

## Profiles

Combine one executor with one software profile, e.g. `-profile singularity,slurm`.

| Executor | Software |
|---|---|
| `local` (default) | `singularity` (recommended) |
| `slurm` | `apptainer` |
| `sge` | `docker` |
| `lsf` | `podman` |
| | `conda` |

`test` runs a small check. `mpi_bremen` is the site the study was run on, kept as
an example of a cluster with node-local storage; `mpi_bremen_share` is the same
cluster with the data on a shared file system.

Use `singularity` for published work: a conda solve re-resolves dependencies at
install time, while an image is the same on every machine.

## Steps

| Step | What it does |
|---|---|
| `REFERENCE` | download the genomes and build the indexes (~40 min, once) |
| `FETCH_BAM` | recover runs that ENA holds only as BAM — the ENA route only; skipped when there is no such manifest |
| `PROFILE` | the analysis: read classification (`--mode reads`) or assembly (`--mode contigs`) |
| `STATS` | the paired differential abundance test |
| `all` | the first three, in order |

## Key results

**Do not filter host reads by MAPQ.** Low MAPQ means the aligner cannot choose
between repeat copies, not that a read is foreign. Filtering on MAPQ called
15.2 % of cockle reads microbial; those reads were 99.33 % unclassified cockle.
CaMi filters on alignment coverage and identity instead.

**Check the false-positive floor before setting a confidence threshold.**
Classifying 2,000,000 fragments of pure cockle DNA — where every bacterial call
is wrong by construction — showed that, with one host assembly and untrimmed
adapters, any setting with `--confidence >= 0.05` reports fewer bacteria than host
DNA alone produces.

| Setting | Real reads | Host-only floor | Signal / noise |
|---|---|---|---|
| **standard-16 conf 0** (default) | 0.0529 % | 0.0101 % | **5.2 ×** |
| PlusPF conf 0 | 0.3700 % | 0.1297 % | 2.9 × |
| standard-16 conf 0.1 | 0.0003 % | 0.0009 % | 0.33 × |

With adapter and poly-G trimming and a host reference covering the host's
diversity (three *C. edule* assemblies), confidence 0.05 gave 31 × over the host
floor against 6 × at 0. The floor depends on the host reference: measure it for
yours ([docs/methods.md](docs/methods.md), section 3).

**`Homo` in a Kraken report is not contamination.** Standard-16 contains one
eukaryote, human. Cockle is absent, so cockle reads are either unclassified or
wrong: the cockle assembly classifies as 99.998 % *Homo sapiens*.

**Run Kaiju as well as Kraken 2, and confirm what only Kaiju finds.** Nucleotide
*k*-mers miss marine organisms with no close relative in a database; protein
search does not. Protein search also places host reads on bacterial proteins:
on 2.2 million cockle reads that escaped a single-assembly host screen, Kaiju
called 5.24 % microbial, Kraken 2 0.0086 %. Treat Kaiju-only taxa as candidates.

**Confirm detections with independent methods.** `--run_confirm` takes every
genus and species that Kraken 2 or Kaiju detects, checks it with the other
classifier and with BLAST against nt on the same reads, and labels it triple,
double or single confirmed. Kaiju-only detections are kept, not discarded. In
the cockle cohort 80 % of genus and 54 % of species detections by Kraken 2 were
confirmed by all three; of the detections only Kaiju made, 7 % and 0.3 %.

## Documentation

| | |
|---|---|
| [docs/usage.md](docs/usage.md) | how to run it |
| [docs/output.md](docs/output.md) | what it writes |
| [docs/methods.md](docs/methods.md) | why the thresholds are what they are |
| [docs/statistics.md](docs/statistics.md) | the paired design and the test |
| [containers/README.md](containers/README.md) | the images |

## Authors

Ali Hakimzadeh and Alicia L. Bruzos.

## Licence

[MIT](LICENSE).
