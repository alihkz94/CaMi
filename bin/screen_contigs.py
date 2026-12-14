#!/usr/bin/env python3
"""
screen_contigs.py -- label every contig as host, human or non-host

    screen_contigs.py --contigs S.contigs.fa.gz --paf S.paf --sample S
                      [--min-cov 0.50] [--min-ident 0.90] [--keep-min 1000]

The rule is the read rule of bin/keep_nonhost.sh carried over to contigs: a
contig is host when alignment blocks of at least --min-ident identity (matches /
block length, gaps included) cover at least --min-cov of its length. Host and
human coverage are counted separately, and the larger one decides the label.
Human targets carry the prefix 'hs|' in the screen index
(modules/local/build_screen_index.nf); every other target is host.

Writes
  S.contig_classes.tsv.gz    contig, length, gc, host_cov, human_cov, class
  S.contig_stats.tsv         long table: subset (all, nonhost, host, human) x
                             minimum length (0, 1000, 2500) -> contigs, bp,
                             N50, L50, longest
  S.nonhost_min<keep>.fa     non-host contigs of at least --keep-min bp
"""
import argparse
import gzip
from collections import defaultdict


def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_fasta(path):
    name, seq = None, []
    with opener(path) as fh:
        for ln in fh:
            if ln.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name, seq = ln[1:].split()[0], []
            else:
                seq.append(ln.strip())
    if name is not None:
        yield name, ''.join(seq)


def merged_len(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def nstats(lengths):
    ls = sorted(lengths, reverse=True)
    total = sum(ls)
    n50 = l50 = acc = 0
    for i, x in enumerate(ls, 1):
        acc += x
        if acc * 2 >= total:
            n50, l50 = x, i
            break
    return len(ls), total, n50, l50, (ls[0] if ls else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--contigs', required=True)
    ap.add_argument('--paf', required=True)
    ap.add_argument('--sample', required=True, help='the assembly unit: a sample or a co-assembly group')
    ap.add_argument('--min-cov', type=float, default=0.50)
    ap.add_argument('--min-ident', type=float, default=0.90)
    ap.add_argument('--keep-min', type=int, default=1000)
    a = ap.parse_args()

    blocks = {'host': defaultdict(list), 'human': defaultdict(list)}
    with open(a.paf) as fh:
        for ln in fh:
            f = ln.rstrip('\n').split('\t')
            if len(f) < 12:
                continue
            query, qs, qe, target = f[0], int(f[2]), int(f[3]), f[5]
            match, block = int(f[9]), int(f[10])
            if block == 0 or match / block < a.min_ident:
                continue
            blocks['human' if target.startswith('hs|') else 'host'][query].append((qs, qe))

    lengths = {'all': [], 'nonhost': [], 'host': [], 'human': []}
    keep = open(f'{a.sample}.nonhost_min{a.keep_min}.fa', 'w')
    with gzip.open(f'{a.sample}.contig_classes.tsv.gz', 'wt') as out:
        out.write('contig\tlength\tgc\thost_cov\thuman_cov\tclass\n')
        for name, seq in read_fasta(a.contigs):
            n = len(seq)
            if n == 0:
                continue
            up = seq.upper()
            gc = (up.count('G') + up.count('C')) / n
            host_cov = merged_len(blocks['host'].get(name, [])) / n
            human_cov = merged_len(blocks['human'].get(name, [])) / n
            if max(host_cov, human_cov) >= a.min_cov:
                label = 'host' if host_cov >= human_cov else 'human'
            else:
                label = 'nonhost'
            out.write(f'{name}\t{n}\t{gc:.4f}\t{host_cov:.3f}\t{human_cov:.3f}\t{label}\n')
            lengths['all'].append(n)
            lengths[label].append(n)
            if label == 'nonhost' and n >= a.keep_min:
                keep.write(f'>{name}\n')
                for i in range(0, n, 80):
                    keep.write(seq[i:i + 80] + '\n')
    keep.close()

    with open(f'{a.sample}.contig_stats.tsv', 'w') as fh:
        fh.write('unit\tsubset\tmin_len\tcontigs\tbp\tN50\tL50\tlongest\n')
        for subset in ('all', 'nonhost', 'host', 'human'):
            for m in (0, 1000, 2500):
                n, bp, n50, l50, mx = nstats([x for x in lengths[subset] if x >= m])
                fh.write(f'{a.sample}\t{subset}\t{m}\t{n}\t{bp}\t{n50}\t{l50}\t{mx}\n')


if __name__ == '__main__':
    main()
