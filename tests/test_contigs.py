#!/usr/bin/env python3
"""
=============================================================================
test_contigs.py — the contig screen and the run summary (--mode contigs)
-----------------------------------------------------------------------------
screen_contigs.py decides, for every contig, whether it is host, human or
non-host. The cases that matter:

  host by coverage   blocks of >= 90% identity covering >= 50% of the contig
  human by prefix    targets named 'hs|...' count as human, everything else host
  low identity       a block below --min-ident is ignored, however long
  overlapping blocks covered length is the union, not the sum
  below threshold    40% covered stays non-host

contig_summary.py then turns the per-sample tables, the fastp JSON and the
MEGAHIT input count into one row per sample. quast_summary.py turns a QUAST
report and Prodigal genes into the per-unit QUAST table; a unit with no nonhost
contig still gets its row.

RUN:  python3 -m unittest discover -s tests
=============================================================================
"""
from __future__ import annotations

import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCREEN = REPO / "bin" / "screen_contigs.py"
SUMMARY = REPO / "bin" / "contig_summary.py"
QUAST_SUMMARY = REPO / "bin" / "quast_summary.py"
QUAST_MODULE = REPO / "modules" / "local" / "quast.nf"

QUAST_HEADER = ["Assembly", "# contigs", "Total length", "Largest contig", "N50", "N90", "auN",
                "L50", "L90", "GC (%)", "# contigs (>= 10000 bp)", "Total length (>= 10000 bp)",
                "# contigs (>= 50000 bp)", "Total length (>= 50000 bp)"]

CONTIGS = {
    "s1__k141_1": "ACGT" * 500,    # 2000 bp, host: 1200 bp covered at 99%
    "s1__k141_2": "GGCC" * 300,    # 1200 bp, human: 1000 bp at 98%
    "s1__k141_3": "AATT" * 400,    # 1600 bp, one long block at 80% -> non-host
    "s1__k141_4": "ACGA" * 250,    # 1000 bp, overlapping blocks 0-300, 200-400 -> 40% -> non-host
    "s1__k141_5": "TTGA" * 100,    # 400 bp, no hit -> non-host, below keep-min
}


def paf(q, qlen, qs, qe, target, match, block):
    return "\t".join(map(str, [q, qlen, qs, qe, "+", target, 10**6, 0, qe - qs, match, block, 60])) + "\n"


class ContigScreen(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        with gzip.open(self.d / "s1.contigs.fa.gz", "wt") as fh:
            for name, seq in CONTIGS.items():
                fh.write(f">{name} flag=1 multi=3.0 len={len(seq)}\n{seq}\n")
        with open(self.d / "hits.paf", "w") as fh:
            fh.write(paf("s1__k141_1", 2000, 0, 1200, "v12|chr1", 1188, 1200))
            fh.write(paf("s1__k141_2", 1200, 100, 1100, "hs|1", 980, 1000))
            fh.write(paf("s1__k141_3", 1600, 0, 1600, "v12|chr2", 1280, 1600))
            fh.write(paf("s1__k141_4", 1000, 0, 300, "v12|chr3", 300, 300))
            fh.write(paf("s1__k141_4", 1000, 200, 400, "v12|chr3", 200, 200))
        subprocess.run([sys.executable, str(SCREEN), "--contigs", "s1.contigs.fa.gz",
                        "--paf", "hits.paf", "--sample", "s1"], cwd=self.d, check=True)

    def tearDown(self):
        self.tmp.cleanup()

    def classes(self):
        with gzip.open(self.d / "s1.contig_classes.tsv.gz", "rt") as fh:
            next(fh)
            return {r[0]: r for r in (ln.rstrip("\n").split("\t") for ln in fh)}

    def test_labels(self):
        c = self.classes()
        self.assertEqual(c["s1__k141_1"][5], "host")
        self.assertEqual(c["s1__k141_2"][5], "human")
        self.assertEqual(c["s1__k141_3"][5], "nonhost")
        self.assertEqual(c["s1__k141_4"][5], "nonhost")
        self.assertEqual(c["s1__k141_4"][3], "0.400")     # union of 0-300 and 200-400
        self.assertEqual(c["s1__k141_5"][5], "nonhost")

    def test_nonhost_fasta_keeps_long_contigs_only(self):
        names = [ln[1:].strip() for ln in open(self.d / "s1.nonhost_min1000.fa") if ln.startswith(">")]
        self.assertEqual(names, ["s1__k141_3", "s1__k141_4"])

    def test_summary_row(self):
        (self.d / "s1.fastp.json").write_text(json.dumps({"summary": {
            "before_filtering": {"total_reads": 2000}, "after_filtering": {"total_reads": 1800}}}))
        (self.d / "s1.megahit_input.tsv").write_text("unit\tmembers\tread_pairs\ns1\ts1\t900\n")
        subprocess.run([sys.executable, str(SUMMARY)], cwd=self.d, check=True)
        lines = (self.d / "contigs_summary.tsv").read_text().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        self.assertEqual(row["n_samples"], "1")
        self.assertEqual(row["raw_pairs"], "1000")
        self.assertEqual(row["trimmed_pairs"], "900")
        self.assertEqual(row["assembled_pairs"], "900")
        self.assertEqual(row["contigs"], "5")
        self.assertEqual(row["bp_1k"], str(2000 + 1200 + 1600 + 1000))
        self.assertEqual(row["nonhost_bp_1k"], "2600")
        self.assertEqual(row["host_bp_1k"], "2000")
        self.assertEqual(row["human_bp_1k"], "1200")
        self.assertEqual(row["nonhost_share_1k"], f"{2600 / 5800:.4f}")


    def test_coassembly_row_sums_members(self):
        # a co-assembly unit "g1" made of s1 and s2: pairs are summed over members
        for s, before, after in (("s1", 2000, 1800), ("s2", 600, 500)):
            (self.d / f"{s}.fastp.json").write_text(json.dumps({"summary": {
                "before_filtering": {"total_reads": before}, "after_filtering": {"total_reads": after}}}))
        (self.d / "s1.contig_stats.tsv").rename(self.d / "g1.contig_stats.tsv")
        (self.d / "g1.megahit_input.tsv").write_text("unit\tmembers\tread_pairs\ng1\ts1,s2\t1150\n")
        subprocess.run([sys.executable, str(SUMMARY)], cwd=self.d, check=True)
        lines = (self.d / "contigs_summary.tsv").read_text().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        self.assertEqual(row["unit"], "g1")
        self.assertEqual(row["members"], "s1,s2")
        self.assertEqual(row["raw_pairs"], "1300")
        self.assertEqual(row["trimmed_pairs"], "1150")
        self.assertEqual(row["assembled_pairs"], "1150")


    def write_quast(self, cset, values):
        d = self.d / "s1.quast" / cset
        d.mkdir(parents=True)
        (d / "transposed_report.tsv").write_text(
            "\t".join(QUAST_HEADER) + "\n" + "\t".join(["s1"] + [str(v) for v in values]) + "\n")

    def run_quast_summary(self, gff_lines):
        with gzip.open(self.d / "s1.nonhost_genes.gff.gz", "wt") as fh:
            fh.write("".join(gff_lines))
        subprocess.run([sys.executable, str(QUAST_SUMMARY), "--unit", "s1", "--quast-dir", "s1.quast",
                        "--gff", "s1.nonhost_genes.gff.gz", "--contigs", "s1.contigs.fa.gz",
                        "--nonhost", "s1.nonhost_min1000.fa",
                        "--all-min", "500", "--nonhost-min", "1000"], cwd=self.d, check=True)
        lines = (self.d / "s1.quast_summary.tsv").read_text().splitlines()
        return {r["contig_set"]: r for r in (dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:])}

    def test_quast_summary_genes_and_density(self):
        self.write_quast("all", [4, 5800, 2000, 1600, 1000, 1500.0, 2, 4, 50.0, 0, 0, 0, 0])
        self.write_quast("nonhost", [2, 2600, 1600, 1600, 1000, 1369.2, 1, 2, 50.0, 0, 0, 0, 0])
        rows = self.run_quast_summary([
            "# Sequence Data: seqnum=1;seqlen=1600;seqhdr=\"s1__k141_3\"\n",
            "s1__k141_3\tProdigal_v2.6.3\tCDS\t1\t900\t50.0\t+\t0\tID=1_1;partial=00;\n",
            "s1__k141_3\tProdigal_v2.6.3\tCDS\t1000\t1600\t20.0\t-\t0\tID=1_2;partial=01;\n",
            "# Sequence Data: seqnum=2;seqlen=1000;seqhdr=\"s1__k141_4\"\n",
        ])
        self.assertEqual(rows["all"]["bp"], "5800")
        self.assertEqual(rows["all"]["genes"], "")
        self.assertEqual(rows["nonhost"]["N50"], "1600")
        self.assertEqual(rows["nonhost"]["genes"], "2")
        self.assertEqual(rows["nonhost"]["complete_genes"], "1")
        self.assertEqual(rows["nonhost"]["coding_density"], f"{(900 + 601) / 2600:.4f}")
        self.assertEqual(rows["nonhost"]["genes_per_Mbp"], f"{2 / 2600 * 1e6:.1f}")

        # contig_summary.py stacks the table and adds the nonhost QUAST columns
        subprocess.run([sys.executable, str(SUMMARY)], cwd=self.d, check=True)
        self.assertEqual(len((self.d / "quast_summary.tsv").read_text().splitlines()), 3)
        lines = (self.d / "contigs_summary.tsv").read_text().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        self.assertEqual(row["nonhost_auN_1k"], "1369.2")
        self.assertEqual(row["nonhost_coding_density"], f"{1501 / 2600:.4f}")

    def test_quast_summary_without_nonhost_contigs(self):
        # the screen left no nonhost contig: no QUAST report, empty gff, zero row
        (self.d / "s1.nonhost_min1000.fa").write_text("")
        self.write_quast("all", [4, 5800, 2000, 1600, 1000, 1500.0, 2, 4, 50.0, 0, 0, 0, 0])
        rows = self.run_quast_summary([])
        self.assertEqual(rows["nonhost"]["contigs"], "0")
        self.assertEqual(rows["nonhost"]["bp"], "0")
        self.assertEqual(rows["nonhost"]["N50"], "")
        self.assertEqual(rows["nonhost"]["genes"], "0")
        self.assertEqual(rows["nonhost"]["coding_density"], "")

    def test_quast_summary_stops_when_a_report_is_missing(self):
        # contigs present but QUAST did not run: zeros would read as an empty
        # assembly, so the step has to fail instead
        self.write_quast("nonhost", [2, 2600, 1600, 1600, 1000, 1369.2, 1, 2, 50.0, 0, 0, 0, 0])
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_quast_summary([])

    @unittest.skipUnless(shutil.which("pigz"), "pigz not available")
    def test_has_contigs_reads_a_large_file(self):
        # grep leaving the pipe early killed pigz with SIGPIPE, and pipefail
        # turned that into "no contigs" on every file past a few kb
        # the function as the module defines it, however it is written
        fn = ("has_contigs()"
              + QUAST_MODULE.read_text().split("has_contigs()", 1)[1].split("\n\n", 1)[0]
              ).replace("\\$", "$")
        big = self.d / "big.fa.gz"
        with gzip.open(big, "wt") as fh:
            for i in range(20000):
                fh.write(f">c{i}\n{'ACGT' * 75}\n")
        with gzip.open(self.d / "none.fa.gz", "wt") as fh:
            fh.write("")
        script = (f"set -euo pipefail\n{fn}\n"
                  'for f in "$@"; do if has_contigs "$f"; then echo yes; else echo no; fi; done\n')
        out = subprocess.run(["bash", "-c", script, "bash", "big.fa.gz", "none.fa.gz"],
                             cwd=self.d, check=True, capture_output=True, text=True)
        self.assertEqual(out.stdout.split(), ["yes", "no"])

    def test_summary_without_quast_leaves_columns_blank(self):
        subprocess.run([sys.executable, str(SUMMARY)], cwd=self.d, check=True)
        self.assertFalse((self.d / "quast_summary.tsv").exists())
        lines = (self.d / "contigs_summary.tsv").read_text().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        self.assertEqual(row["nonhost_coding_density"], "")


if __name__ == "__main__":
    unittest.main()
