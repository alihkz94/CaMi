/*
 * MEGAHIT — one metagenome assembly per unit (--mode contigs)
 * -----------------------------------------------------------------------------
 * A unit is one sample, or one co-assembly group of --coassembly_groups (all
 * its samples' reads given to MEGAHIT together as comma-separated lists). The
 * same process serves both; subworkflows/local/assemble_contigs.nf includes it
 * a second time as MEGAHIT_COASSEMBLY so the two get their own resources.
 *
 * MEGAHIT with its default k-mer list. --megahit_min_contig_len (200 bp, the
 * MEGAHIT default) and --megahit_args pass through.
 *
 * No deduplication before assembly. MEGAHIT drops k-mers seen once by default,
 * so removing duplicate pairs would lower the counts of the rarest genomes,
 * which are the ones this mode is for.
 *
 * Checkpoints. The assembly runs in --megahit_checkpoint_dir/<unit>, outside
 * the Nextflow work directory, so a retry after a memory kill or a time limit
 * continues from the last finished k (megahit --continue) instead of starting
 * again. MEGAHIT keeps its temporary files on the node ($TMPDIR); when a retry
 * lands on a node that cannot see them, the assembly starts again from the reads.
 *
 * A checkpoint is reused only for the same inputs and settings. The directory is
 * keyed on the unit name, so a later run with other reads (--assembly_reads,
 * other members, other trimming) or other MEGAHIT options would otherwise pick up
 * the old assembly: megahit --continue ignores every option except -o. Each
 * checkpoint holds a fingerprint (input file names and sizes, MEGAHIT options);
 * when it differs, the checkpoint is deleted and the assembly starts again.
 * After a successful copy, intermediate_contigs/ is removed; final.contigs.fa,
 * log and options.json stay until the checkpoint directory is deleted.
 *
 * Contig names get the unit as a prefix (<unit>__k141_123), so contigs from
 * several units can be pooled without name clashes. <unit>.megahit_input.tsv
 * lists the samples that went in, so a member dropped upstream is visible.
 */
process MEGAHIT {
    tag "$unit"

    input:
    tuple val(unit), val(members), path(r1, arity: '1..*'), path(r2, arity: '1..*')

    output:
    tuple val(unit), path("${unit}.contigs.fa.gz"), emit: contigs
    path "${unit}.megahit_input.tsv", emit: input_stats
    path "${unit}.megahit.log",       emit: log
    path "${unit}.megahit_options.json"
    path "${unit}.megahit.versions.txt"

    script:
    def mem     = (task.memory.toBytes() * 0.90) as long
    def presets = params.megahit_presets ? "--presets ${params.megahit_presets}" : ''
    def extra   = params.megahit_args ?: ''
    """
    set -euo pipefail
    R1=\$(for f in ${r1}; do readlink -f \$f; done | paste -sd,)
    R2=\$(for f in ${r2}; do readlink -f \$f; done | paste -sd,)
    CK=${params.megahit_checkpoint_dir}/${unit}
    mkdir -p ${params.megahit_checkpoint_dir}
    TMP=\${TMPDIR:-\$PWD}/megahit_${unit}

    tmp_of() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["temp_dir"])' "\$1"; }

    # What this assembly is made of. A checkpoint with another fingerprint is stale.
    FP=\$( { for f in \$(echo \$R1,\$R2 | tr , ' '); do echo "\$(basename \$f) \$(stat -L -c %s \$f)"; done
            echo "min_contig_len=${params.megahit_min_contig_len} presets=${presets} args=${extra}"; } | md5sum | cut -d' ' -f1 )
    if [ -d \$CK ] && [ "\$(cat \$CK.fingerprint 2>/dev/null)" != "\$FP" ]; then
        echo "checkpoint \$CK was made from other inputs or options: starting again"
        rm -rf \$CK
    fi
    echo \$FP > \$CK.fingerprint

    if [ -s \$CK/final.contigs.fa ] && grep -q 'ALL DONE' \$CK/log 2>/dev/null; then
        echo "checkpoint complete: \$CK"
    elif [ -s \$CK/options.json ] && [ -d "\$(tmp_of \$CK/options.json)" ]; then
        megahit --continue -o \$CK
    else
        rm -rf \$CK \$TMP; mkdir -p \$TMP
        megahit -1 \$R1 -2 \$R2 -t ${task.cpus} -m ${mem} \\
            --min-contig-len ${params.megahit_min_contig_len} ${presets} ${extra} \\
            --tmp-dir \$TMP -o \$CK
    fi
    test -s \$CK/final.contigs.fa

    sed 's/^>/>${unit}__/' \$CK/final.contigs.fa | pigz -p ${task.cpus} > ${unit}.contigs.fa.gz
    cp \$CK/log ${unit}.megahit.log
    cp \$CK/options.json ${unit}.megahit_options.json
    rm -rf \$CK/intermediate_contigs

    # MEGAHIT logs "pe, <N> reads" per library: N counts both mates.
    reads=\$( (grep -o 'pe, [0-9]* reads' ${unit}.megahit.log || true) | awk '{s += \$2} END {print s + 0}')
    printf 'unit\\tmembers\\tread_pairs\\n%s\\t%s\\t%s\\n' ${unit} ${members.join(',')} \$(( reads / 2 )) > ${unit}.megahit_input.tsv
    megahit --version > ${unit}.megahit.versions.txt
    """
}
