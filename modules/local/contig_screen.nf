/*
 * CONTIG_SCREEN — label each contig host, human or non-host
 * -----------------------------------------------------------------------------
 * minimap2 -c -x asm20 against the screen index, then bin/screen_contigs.py:
 * a contig is host (or human) when blocks of at least --screen_min_ident
 * identity cover at least --screen_min_cov of it. This is the read rule of
 * bin/keep_nonhost.sh applied to contigs. The same screen runs whether the
 * reads were host-filtered or not, so the non-host part of both kinds of
 * assembly can be compared directly.
 *
 * --no-hash-name: minimap2 breaks ties between equally good alignments with a
 * hash of the query name. Contig names carry the unit, so the same contig in two
 * units could keep a different primary hit (host or human, above or below the
 * identity cut) and get a different label. Without the name hash the label
 * depends on the sequence alone.
 */
process CONTIG_SCREEN {
    tag "$unit"

    input:
    tuple val(unit), path(contigs)
    path screen_idx

    output:
    path "${unit}.contig_stats.tsv", emit: stats
    path "${unit}.contig_classes.tsv.gz"
    tuple val(unit), path("${unit}.nonhost_min${params.nonhost_min_len}.fa.gz"), emit: nonhost
    path "${unit}.screen.paf.gz"

    script:
    """
    set -euo pipefail
    minimap2 -c -x asm20 --secondary=no --no-hash-name -t ${task.cpus} ${screen_idx} ${contigs} > hits.paf 2> minimap2.log
    screen_contigs.py --contigs ${contigs} --paf hits.paf --sample ${unit} \\
        --min-cov ${params.screen_min_cov} --min-ident ${params.screen_min_ident} \\
        --keep-min ${params.nonhost_min_len}
    pigz -p ${task.cpus} ${unit}.nonhost_min${params.nonhost_min_len}.fa
    pigz -p ${task.cpus} -c hits.paf > ${unit}.screen.paf.gz
    rm -f hits.paf
    """
}
