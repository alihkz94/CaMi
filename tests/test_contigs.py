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
MEGAHIT input count into one row per sample.

RUN:  python3 -m unittest discover -s tests
=============================================================================
"""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCREEN = REPO / "bin" / "screen_contigs.py"
SUMMARY = REPO / "bin" / "contig_summary.py"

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


if __name__ == "__main__":
    unittest.main()
