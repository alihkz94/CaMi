#!/usr/bin/env python3
"""
quast_summary.py -- QUAST statistics and Prodigal genes of one unit, as one table

    quast_summary.py --unit U --quast-dir U.quast --gff U.nonhost_genes.gff.gz \\
        --contigs U.contigs.fa.gz --nonhost U.nonhost_min1000.fa.gz \\
        --all-min 500 --nonhost-min 1000

Reads
  <quast-dir>/{all,nonhost}/transposed_report.tsv   QUAST, one assembly each
  <gff>                                             Prodigal -p meta on the nonhost set
  <contigs>, <nonhost>                              the contigs themselves (gzip or plain)

Writes <unit>.quast_summary.tsv, two rows (contig_set all and nonhost):
  min_len                      the shortest contig counted
  contigs, bp                  contigs and bp of at least min_len
  largest, N50, N90, auN, L50, L90, GC_pct   QUAST definitions
  contigs_10k, bp_10k, contigs_50k, bp_50k   contigs of at least 10 and 50 kb
  genes, complete_genes        Prodigal genes; complete = no partial end (nonhost only)
  genes_per_Mbp, coding_density   genes and gene bp per contig bp (nonhost only)

A set without contigs (no QUAST report) gets zeros and blank N50 and the like.
A set whose contigs are there but whose report is missing stops the run, because
zeros would read as an empty assembly.
"""
import argparse
import csv
import gzip
import os

QUAST_COLUMNS = [  # QUAST column -> output column
    ('# contigs', 'contigs'), ('Total length', 'bp'), ('Largest contig', 'largest'),
    ('N50', 'N50'), ('N90', 'N90'), ('auN', 'auN'), ('L50', 'L50'), ('L90', 'L90'),
    ('GC (%)', 'GC_pct'),
    ('# contigs (>= 10000 bp)', 'contigs_10k'), ('Total length (>= 10000 bp)', 'bp_10k'),
    ('# contigs (>= 50000 bp)', 'contigs_50k'), ('Total length (>= 50000 bp)', 'bp_50k'),
]
COLUMNS = (['unit', 'contig_set', 'min_len'] + [c for _, c in QUAST_COLUMNS]
           + ['genes', 'complete_genes', 'genes_per_Mbp', 'coding_density'])
ZERO = {'contigs', 'bp', 'contigs_10k', 'bp_10k', 'contigs_50k', 'bp_50k'}


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def has_contigs(path):
    with opener(path) as fh:
        for line in fh:
            if line.startswith('>'):
                return True
    return False


def quast_row(path):
    if not os.path.exists(path):
        return {c: ('0' if c in ZERO else '') for _, c in QUAST_COLUMNS}
    with open(path) as fh:
        row = next(csv.DictReader(fh, delimiter='\t'))
    return {c: row.get(q, '') for q, c in QUAST_COLUMNS}


def fasta_bp(path, min_len):
    total = length = 0
    with opener(path) as fh:
        for line in fh:
            if line.startswith('>'):
                total += length if length >= min_len else 0
                length = 0
            else:
                length += len(line.strip())
    return total + (length if length >= min_len else 0)


def genes(path):
    n = complete = gene_bp = 0
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            n += 1
            gene_bp += int(f[4]) - int(f[3]) + 1
            complete += 'partial=00' in f[8]
    return n, complete, gene_bp


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--unit', required=True)
    ap.add_argument('--quast-dir', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--contigs', required=True)
    ap.add_argument('--nonhost', required=True)
    ap.add_argument('--all-min', type=int, default=500)
    ap.add_argument('--nonhost-min', type=int, default=1000)
    a = ap.parse_args()

    rows = []
    for cset, min_len, fasta in (('all', a.all_min, a.contigs),
                                 ('nonhost', a.nonhost_min, a.nonhost)):
        r = {'unit': a.unit, 'contig_set': cset, 'min_len': min_len}
        report = os.path.join(a.quast_dir, cset, 'transposed_report.tsv')
        if not os.path.exists(report) and has_contigs(fasta):
            raise SystemExit(
                f'{a.unit}: {fasta} has contigs but {report} is missing; '
                'QUAST did not run on the ' + cset + ' set')
        r.update(quast_row(report))
        r.update({'genes': '', 'complete_genes': '', 'genes_per_Mbp': '', 'coding_density': ''})
        if cset == 'nonhost':
            n, complete, gene_bp = genes(a.gff)
            bp = fasta_bp(a.nonhost, min_len)
            r.update({'genes': n, 'complete_genes': complete,
                      'genes_per_Mbp': f'{n / bp * 1e6:.1f}' if bp else '',
                      'coding_density': f'{gene_bp / bp:.4f}' if bp else ''})
        rows.append(r)

    with open(f'{a.unit}.quast_summary.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__ == '__main__':
    main()
