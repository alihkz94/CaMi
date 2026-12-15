# Output

The pipeline writes one directory for each step. The steps have numbers, so the
order of the analysis is clear. Each directory holds the files of ALL samples for
that step. Every file starts with the sample code.

```
results/
├── 01_trimmed/          adapter, poly-G and quality trimming (fastp)
├── 02_host_removed/     cockle reads removed (BWA-MEM2)
├── 03_human_removed/    human reads removed (minimap2)
├── 04_dedup/            duplicates removed — THE MICROBIAL READ SET
├── 05_kraken2/          taxonomic assignment (Kraken 2)
├── 06_bracken/          abundance estimates (Bracken)
├── 07_kaiju/            protein level assignment (Kaiju) — absent with --run_kaiju false
├── 08_summary/          the tables that combine all samples
├── 09_tables/           --step STATS: tidy counts, metadata, integrity report
├── 10_pairs/            --step STATS: the tumour/matched-host pairs and tiers
├── 11_paired_test/      --step STATS: the differential abundance results
├── 12_confirmation/     every detection checked by Kaiju and BLAST — ONLY with --run_confirm
├── 13_megahit/          --mode contigs: one assembly per sample or co-assembly group (MEGAHIT)
├── 14_contig_screen/    --mode contigs: each contig labeled host, human or non-host
├── 15_contig_summary/   --mode contigs: one table for every assembly unit
├── 16_quast/            --mode contigs: QUAST and genes per unit — absent with --run_quast false
└── pipeline_info/       run reports from Nextflow
```

`--mode reads` (the default) writes 01 to 12. `--mode contigs` writes 01, then
13 to 16; it writes 02 and 03 only with `--assembly_reads nonhost`, and 16 only
with `--run_quast true` (the default).

Directory `07_kaiju` is absent with `--run_kaiju false`. The number stays
reserved, so the same step always has the same number. Directories 09 to 11 appear
only after `--step STATS`.

## Sample names

All output files use the **sample name** — the `sample` column of the
samplesheet, or, on the ENA route, the sample code such as `EICE18_906H-wga`.

`08_summary/sample_accession_map.tsv` connects each sample to where it came from.
On the ENA route that is the run accession; on the samplesheet and directory
routes there is no accession and the column holds `-`.

On the ENA route the raw files in `fastq/` keep their accession names. That
directory is the archive copy, and its names must stay the same.

---

## 01_trimmed

fastp removes the adapters (`--adapter_r1`, `--adapter_r2`), poly-G tails and low
quality bases, then drops low-complexity reads and reads shorter than
`--min_read_len`. See `methods.md`, section 8.

| File | Content |
|---|---|
| `<sample>.fastp.json` | Trimming statistics, and the insert size histogram |
| `<sample>.fastp.html` | The same statistics as a page you can read |
| `<sample>.fastp.log` | Messages from the program |
| `<sample>.trim_1.fastq.gz` | Trimmed reads — **only with `--publish_intermediates`** |

The trimmed reads are almost as large as the raw input. To publish them for 498
samples costs about 12 TB, and the next step reads them from the work directory
anyway. Use `--publish_intermediates` when you must inspect one sample.

## 02_host_removed

| File | Content |
|---|---|
| `<sample>.bwa-mem2.cockle.log` | Alignment messages |
| `<sample>.nohost_1.fastq.gz` | Reads after cockle removal — **only with `--publish_intermediates`** |

A read is host when it aligns over at least `--host_min_cov` of its length at no
more than `--host_max_div` divergence. See `docs/methods.md`: the rule went
through two wrong versions before this one, and the wrong versions changed the
result by a factor of 14.

## 03_human_removed

Same pattern as step 02, with minimap2 against GRCh38.

## 04_dedup

**This is the microbial read set. It is the useful product of the pipeline.**

| File | Content |
|---|---|
| `<sample>.nonhost_1.fastq.gz` | Microbial reads, forward |
| `<sample>.nonhost_2.fastq.gz` | Microbial reads, reverse |
| `<sample>.dedup.json` | Duplicate statistics |
| `<sample>.dedup.log` | Messages from the program |

These files are always published. After host and human removal the set is a few
percent of the raw data, so the cost is small. Use these files for assembly, for
a protein level search with Kaiju, or for a targeted BLAST search.

## 05_kraken2

| File | Content |
|---|---|
| `<sample>.kraken2.report` | The full taxonomy tree with read counts |
| `<sample>.kraken2.log` | Messages from the program |

## 06_bracken

| File | Content |
|---|---|
| `<sample>.bracken.genus.tsv` | Abundance for each genus |
| `<sample>.bracken.species.tsv` | Abundance for each species |
| `<sample>.bracken.*.log` | Messages from the program |

Bracken can fail when a report has almost no classified reads. The pipeline then
writes an empty table and continues. The QC report shows the sample as low power.

## 07_kaiju

Written unless `--run_kaiju false`.

| File | Content |
|---|---|
| `<sample>.kaiju.summary.tsv` | Read counts for each kingdom |
| `<sample>.kaiju.phylum.tsv` | Read counts for each phylum |
| `<sample>.kaiju.species.tsv` | Read counts for each species |

Kaiju searches protein sequence, so it finds organisms that have no close relative
in any nucleotide database. It also places some host reads on bacterial proteins
(`methods.md`, section 5). Use Kraken 2 and Bracken for the abundance backbone,
and treat taxa that only Kaiju reports as candidates to confirm with
`--run_confirm`.

## 08_summary

| File | Content |
|---|---|
| `qc_report.tsv` | One row for each check, for each sample |
| `microbial_summary.csv` | One row for each sample, with the read counts at each step |
| `sample_accession_map.tsv` | Sample code and ENA accession, side by side |

### How to read the QC report

| Check | Meaning |
|---|---|
| `microbial_count` | WARN below 100 pairs, FAIL below 10. The sample has low power. |
| `dominant_taxon` | WARN when the first genus is not a marine organism. |

A WARN does not stop the pipeline. It marks a sample for you to look at.

### Important: `dominant_taxon = Homo` is expected, and it is NOT contamination

The standard-16 database holds exactly ONE eukaryote: human. Cockle is not in it,
so a cockle read can never be named correctly — it can only be unclassified, or
wrong. When the whole cockle assembly was classified, 99.998% of it was called
*Homo sapiens*.

So `Homo` in these reports means "host DNA that the aligner did not remove". It
does not mean a person touched the sample. Judge human contamination from the
alignment rate in `03_human_removed/<sample>.minimap2.human.log`, not from this
check.

## 12_confirmation

Written only with `--run_confirm`. See `docs/methods.md`, section 9.

| File | Content |
|---|---|
| `confirmation_long.tsv` | One row for each detection (sample, genus or species) by Kraken 2 or Kaiju: `detected_by` (`kraken`, `kaiju` or `kraken+kaiju`), the evidence of the other two methods, each leg's verdict, and the `tier` |
| `per_sample/<sample>.confirmation.tsv` | The same rows, one file for each sample |
| `summary.tsv` | Detection counts by rank, tier and verdicts |
| `blast_reads.tsv.gz` | Every BLAST query: its category (agree, nohit, far, …), best identity and best-hit taxids |
| `params.json` | Thresholds, taxonomy checksums, counts, and checksums of the outputs |
| `confirm_incomplete.txt` | Samples that could not be confirmed (a failed task). Absent when every sample was confirmed |

To keep only well-supported detections, filter `confirmation_long.tsv` on
`tier == triple`. Rows with `detected_by == kaiju` are taxa only Kaiju detects;
their abundance is in `kaiju_reads` and `kaiju_rel_abundance` (Kaiju's own counts),
and their Kraken 2 leg is in the `kraken_*` columns. Keep `blast_status == no_close_hit` in mind: it means nt holds
no close reference, not that the taxon is absent.

`ncbi_name` is the current NCBI name of the taxon. `kraken_name` is the name in
the Kraken 2 database, which can be older.

## 13_megahit

`--mode contigs` only. One set of files per unit: a sample, or a co-assembly
group of `--coassembly_groups`. Files in 13 to 15 are named by unit.

| File | Content |
|---|---|
| `<unit>.contigs.fa.gz` | the contigs, named `<unit>__k141_<n>`; the MEGAHIT header (flag, multi = k-mer depth, len) is kept |
| `<unit>.megahit_input.tsv` | the samples assembled in the unit, and the read pairs MEGAHIT read |
| `<unit>.megahit.log` | the MEGAHIT log |
| `<unit>.megahit_options.json` | every MEGAHIT setting, as MEGAHIT recorded it |
| `<unit>.megahit.versions.txt` | the MEGAHIT version |

## 14_contig_screen

| File | Content |
|---|---|
| `<unit>.contig_classes.tsv.gz` | per contig: length, GC, share covered by host and by human alignments, class (`host`, `human`, `nonhost`) |
| `<unit>.contig_stats.tsv` | contigs, bp, N50, L50 and longest contig for all / non-host / host / human contigs, at minimum lengths 0, 1,000 and 2,500 bp |
| `<unit>.nonhost_min1000.fa.gz` | non-host contigs of at least `--nonhost_min_len` bp |
| `<unit>.screen.paf.gz` | the minimap2 alignments the classes come from |

When the run builds the screen index, `screen.asm20.mmi` and its checksums
(`screen.asm20.md5`) are written to `--refdir`, for reuse with `--screen_idx`.

`nonhost` means "not called host or human", not "microbial": see
[methods.md, section 10](methods.md#10-the-contigs-mode---mode-contigs).

## 15_contig_summary

| File | Content |
|---|---|
| `contigs_summary.tsv` | one row per unit: its samples, read pairs (raw and trimmed summed over them, assembled), contig statistics, non-host, host and human bp in contigs of at least 1 kb, and three QUAST/Prodigal columns for the non-host contigs. Columns are defined in `bin/contig_summary.py` |
| `contig_stats_long.tsv` | every `contig_stats.tsv` in one table |
| `quast_summary.tsv` | every `<unit>.quast_summary.tsv` in one table — only with `--run_quast true` |
| `sample_accession_map.tsv` | which input each sample came from |

A unit whose assembly or screen failed after its retries is absent from these
tables and listed in `pipeline_info/trace.txt`. A sample that failed before a
co-assembly is missing from that group's `members`.

## 16_quast

Written unless `--run_quast false`. QUAST runs without a reference, twice per
unit: on all contigs of at least `--quast_min_contig` bp, and on the non-host
contigs of at least `--nonhost_min_len` bp.

| File | Content |
|---|---|
| `<unit>.quast_summary.tsv` | two rows (`all`, `nonhost`): contigs, bp, largest, N50, N90, auN, L50, L90, GC, contigs and bp at 10 kb and 50 kb, and for `nonhost` the Prodigal genes, complete genes, genes per Mbp and coding density. Columns are defined in `bin/quast_summary.py` |
| `<unit>.quast/{all,nonhost}/` | the QUAST output, including `report.html` and `report.pdf` |
| `<unit>.nonhost_genes.gff.gz` | the Prodigal genes of the non-host contigs |
| `<unit>.quast.versions.txt` | the QUAST and Prodigal versions |

Coding density (gene bp / contig bp) tells host-like from microbial sequence
without a database: see [methods.md, section 10](methods.md#10-the-contigs-mode---mode-contigs).

## pipeline_info

Nextflow writes `report.html`, `timeline.html`, `trace.txt`, and `dag.html`.
Use `trace.txt` to find the memory and time that each task used. Use it to
correct the resource requests before the next large run.
