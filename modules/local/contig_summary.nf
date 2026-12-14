/*
 * CONTIG_SUMMARY — one table for every assembly unit (sample or co-assembly group)
 * -----------------------------------------------------------------------------
 * The per-sample files are real inputs, not read from the published directory,
 * for the reason given in modules/local/aggregate_qc.nf. Column definitions are
 * in bin/contig_summary.py.
 */
process CONTIG_SUMMARY {
    input:
    path stats
    path input_stats
    path fastp_json

    output:
    path "contigs_summary.tsv",   emit: summary
    path "contig_stats_long.tsv"

    script:
    """
    contig_summary.py --out-dir .
    """
}
