#!/usr/bin/env python3
"""
contig_summary.py -- one table for every assembly unit

    contig_summary.py --out-dir .   (run inside the task directory)

A unit is one sample, or one co-assembly group (--coassembly_groups).

Reads, from the working directory:
  <unit>.contig_stats.tsv     bin/screen_contigs.py
  <unit>.megahit_input.tsv    modules/local/megahit.nf: members, pairs MEGAHIT read
  <sample>.fastp.json         modules/local/subsample_trim.nf, one per sample
  <unit>.quast_summary.tsv    bin/quast_summary.py (absent with --run_quast false)

Writes
  contig_stats_long.tsv   every per-unit stats table stacked
  contigs_summary.tsv     one row per unit (columns below)
  quast_summary.tsv       every per-unit QUAST table stacked (only when QUAST ran)

Column definitions:
  unit, n_samples, members   the unit and the samples assembled in it
  raw_pairs, trimmed_pairs   fastp, before and after filtering, summed over members
  assembled_pairs            pairs given to MEGAHIT (after host and human
                             removal when --assembly_reads nonhost)
  contigs, bp, N50, longest  all contigs, MEGAHIT minimum length (200 bp)
  *_1k                       contigs of at least 1,000 bp
  nonhost_*                  contigs the screen did not assign to host or human
  nonhost_share_1k           nonhost_bp_1k / bp_1k
  nonhost_auN_1k, nonhost_contigs_10k, nonhost_coding_density
                             from QUAST and Prodigal on the nonhost contigs
                             (bin/quast_summary.py); blank without QUAST
"""
import argparse
import glob
import json
import os
import sys

COLUMNS = ['unit', 'n_samples', 'members', 'raw_pairs', 'trimmed_pairs', 'assembled_pairs',
           'contigs', 'bp', 'N50', 'longest',
           'contigs_1k', 'bp_1k', 'N50_1k',
           'nonhost_contigs_1k', 'nonhost_bp_1k', 'nonhost_N50_1k', 'nonhost_longest',
           'host_bp_1k', 'human_bp_1k', 'nonhost_share_1k',
           'nonhost_auN_1k', 'nonhost_contigs_10k', 'nonhost_coding_density']


def read_stats(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        for ln in fh:
            r = dict(zip(header, ln.rstrip('\n').split('\t')))
            rows[(r['subset'], int(r['min_len']))] = r
    return header, rows


def fastp_pairs(samples):
    """Raw and trimmed pairs summed over samples; blank if any fastp JSON is missing."""
    raw = trimmed = 0
    for s in samples:
        path = f'{s}.fastp.json'
        if not os.path.exists(path):
            return '', ''
        with open(path) as fh:
            summ = json.load(fh)['summary']
        raw += summ['before_filtering']['total_reads'] // 2
        trimmed += summ['after_filtering']['total_reads'] // 2
    return str(raw), str(trimmed)


def read_quast():
    """Stack the per-unit QUAST tables; return (header, rows, {unit: nonhost row})."""
    header, rows, nonhost = None, [], {}
    for path in sorted(glob.glob('*.quast_summary.tsv')):
        with open(path) as fh:
            h = fh.readline().rstrip('\n').split('\t')
            header = header or h
            for ln in fh:
                r = dict(zip(h, ln.rstrip('\n').split('\t')))
                rows.append(ln if ln.endswith('\n') else ln + '\n')
                if r['contig_set'] == 'nonhost':
                    nonhost[r['unit']] = r
    return header, rows, nonhost


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--out-dir', default='.')
    a = ap.parse_args()

    stats_files = sorted(glob.glob('*.contig_stats.tsv'))
    if not stats_files:
        sys.exit('no *.contig_stats.tsv in the working directory')

    long_out = open(os.path.join(a.out_dir, 'contig_stats_long.tsv'), 'w')
    wide_out = open(os.path.join(a.out_dir, 'contigs_summary.tsv'), 'w')
    wide_out.write('\t'.join(COLUMNS) + '\n')
    wrote_header = False

    q_header, q_rows, q_nonhost = read_quast()
    if q_header:
        with open(os.path.join(a.out_dir, 'quast_summary.tsv'), 'w') as fh:
            fh.write('\t'.join(q_header) + '\n')
            fh.writelines(q_rows)

    for path in stats_files:
        unit = os.path.basename(path)[:-len('.contig_stats.tsv')]
        header, st = read_stats(path)
        with open(path) as fh:
            lines = fh.readlines()
        if not wrote_header:
            long_out.write(lines[0])
            wrote_header = True
        long_out.writelines(lines[1:])

        members, assembled = [unit], ''
        if os.path.exists(f'{unit}.megahit_input.tsv'):
            with open(f'{unit}.megahit_input.tsv') as fh:
                fh.readline()
                f = fh.readline().rstrip('\n').split('\t')
                members, assembled = f[1].split(','), f[2]
        raw, trimmed = fastp_pairs(members)

        all0, all1 = st[('all', 0)], st[('all', 1000)]
        nh1 = st[('nonhost', 1000)]
        bp1 = int(all1['bp'])
        share = f"{int(nh1['bp']) / bp1:.4f}" if bp1 else ''
        row = [unit, str(len(members)), ','.join(members), raw, trimmed, assembled,
               all0['contigs'], all0['bp'], all0['N50'], all0['longest'],
               all1['contigs'], all1['bp'], all1['N50'],
               nh1['contigs'], nh1['bp'], nh1['N50'], st[('nonhost', 0)]['longest'],
               st[('host', 1000)]['bp'], st[('human', 1000)]['bp'], share]
        q = q_nonhost.get(unit, {})
        row += [q.get('auN', ''), q.get('contigs_10k', ''), q.get('coding_density', '')]
        wide_out.write('\t'.join(row) + '\n')

    long_out.close()
    wide_out.close()


if __name__ == '__main__':
    main()
