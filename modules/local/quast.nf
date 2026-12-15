/*
 * QUAST — assembly statistics and genes for one unit (sample or co-assembly group)
 * -----------------------------------------------------------------------------
 * QUAST without a reference, twice:
 *   all      every contig of at least --quast_min_contig bp
 *   nonhost  the contigs CONTIG_SCREEN did not assign to host or human
 *            (<unit>.nonhost_min<--nonhost_min_len>.fa.gz)
 * Prodigal -p meta predicts genes on the nonhost set. QUAST's own gene finder
 * (GeneMark) needs a license key, and a prokaryotic gene caller is not
 * meaningful on host contigs, so the genes are called here, on nonhost only.
 * Coding density (gene bp / contig bp) separates microbial from host-like
 * sequence without any database: see docs/methods.md, section 10.
 *
 * bin/quast_summary.py turns both reports and the genes into one small table,
 * <unit>.quast_summary.tsv, which CONTIG_SUMMARY stacks for the run.
 */
process QUAST {
    tag "$unit"

    input:
    tuple val(unit), path(contigs), path(nonhost)

    output:
    path "${unit}.quast_summary.tsv", emit: summary
    path "${unit}.quast"
    path "${unit}.nonhost_genes.gff.gz"
    path "${unit}.quast.versions.txt"

    script:
    def thresholds = '0,1000,2500,5000,10000,25000,50000'
    """
    set -euo pipefail
    # grep leaves the pipe early, which kills pigz with SIGPIPE; without the
    # guard pipefail reports that as "no contigs" on every file large enough
    # for pigz to still be writing.
    has_contigs() {
        local first
        first=\$( { pigz -dcf "\$1" || true; } | head -n 1 ) || true
        [[ \${first:0:1} == '>' ]]
    }

    # QUAST stops with an error on a file without contigs; a unit whose screen
    # left no nonhost contig still gets its row, with zeros.
    for set in all nonhost; do
        if [[ \$set == all ]]; then f=${contigs}; min=${params.quast_min_contig}
        else                        f=${nonhost}; min=${params.nonhost_min_len}; fi
        if has_contigs "\$f"; then
            quast.py "\$f" -l ${unit} -o ${unit}.quast/\$set --threads ${task.cpus} \\
                --min-contig \$min --contig-thresholds ${thresholds} --no-icarus
        else
            mkdir -p ${unit}.quast/\$set
        fi
    done

    if has_contigs ${nonhost}; then
        pigz -dcf ${nonhost} | prodigal -p meta -q -f gff -o ${unit}.nonhost_genes.gff
    else
        : > ${unit}.nonhost_genes.gff
    fi
    pigz -p ${task.cpus} ${unit}.nonhost_genes.gff

    quast_summary.py --unit ${unit} --quast-dir ${unit}.quast --gff ${unit}.nonhost_genes.gff.gz \\
        --contigs ${contigs} --nonhost ${nonhost} \\
        --all-min ${params.quast_min_contig} --nonhost-min ${params.nonhost_min_len}

    { quast.py --version 2>&1 | tail -n 1; prodigal -v 2>&1 | grep -m1 Prodigal || true; } > ${unit}.quast.versions.txt
    """
}
