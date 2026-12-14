/*
 * BUILD_SCREEN_INDEX — one minimap2 index of host and human, for the contig screen
 * -----------------------------------------------------------------------------
 * Every host assembly given (--screen_host_fa, one or several) plus the human
 * genome. Human sequence names get the prefix 'hs|' so that bin/screen_contigs.py
 * can tell the two apart. Preset asm20, because the contigs are compared with a
 * heterozygous, divergent host; -I 16G keeps the whole reference in one index
 * part, so every contig is compared with all of it at once.
 *
 * Published to --refdir, like the other indexes, so a later run can reuse it
 * with --screen_idx instead of building it again.
 */
process BUILD_SCREEN_INDEX {
    tag "screen index"

    input:
    path host_fa, stageAs: 'host_??/*'
    path human_fa

    output:
    path "screen.asm20.mmi", emit: mmi
    path "screen.asm20.md5"

    script:
    """
    set -euo pipefail
    { for f in ${host_fa}; do pigz -dcf "\$f"; done
      pigz -dcf ${human_fa} | sed 's/^>/>hs|/'; } > screen_ref.fa
    minimap2 -x asm20 -I 16G -t ${task.cpus} -d screen.asm20.mmi screen_ref.fa 2> index.log
    md5sum ${host_fa} ${human_fa} screen.asm20.mmi > screen.asm20.md5
    rm -f screen_ref.fa
    """
}
