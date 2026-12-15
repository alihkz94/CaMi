/*
 * ASSEMBLE_CONTIGS — the contigs mode (--mode contigs)
 * -----------------------------------------------------------------------------
 *   SUBSAMPLE_TRIM -> [HOST_REMOVAL -> HUMAN_REMOVAL]   only with --assembly_reads nonhost
 *                  -> MEGAHIT                          one assembly per sample
 *                  -> MEGAHIT_COASSEMBLY               one per group of --coassembly_groups
 *                  -> CONTIG_SCREEN                    host / human / non-host per contig
 *                  -> QUAST                            statistics and genes per unit
 *                                                      (--run_quast false leaves it out)
 *                  -> CONTIG_SUMMARY                   one table for the run
 *
 * The trimming step is the same process as in the reads mode, with the same
 * settings, so a run in one mode followed by -resume in the other reuses it.
 *
 * --assembly_reads trimmed (default) assembles every trimmed read, host and human
 * included, and leaves the separation to CONTIG_SCREEN. --assembly_reads nonhost
 * removes host and human reads first, with the reads-mode rule; the assemblies
 * are then far smaller and faster. docs/methods.md, section 10, compares the two.
 *
 * --coassembly_groups FILE (sample,group) adds one co-assembly per group, made
 * from the same reads. --per_sample_assembly false leaves out the single-sample
 * assemblies. Downstream everything is per unit: a sample or a group.
 */

include { SUBSAMPLE_TRIM     } from '../../modules/local/subsample_trim'
include { HOST_REMOVAL       } from '../../modules/local/host_removal'
include { HUMAN_REMOVAL      } from '../../modules/local/human_removal'
include { MEGAHIT            } from '../../modules/local/megahit'
include { MEGAHIT as MEGAHIT_COASSEMBLY } from '../../modules/local/megahit'
include { BUILD_SCREEN_INDEX } from '../../modules/local/build_screen_index'
include { CONTIG_SCREEN      } from '../../modules/local/contig_screen'
include { QUAST              } from '../../modules/local/quast'
include { CONTIG_SUMMARY     } from '../../modules/local/contig_summary'
include { resolveInputs      } from '../../lib/helpers'
include { coassemblyGroups   } from '../../lib/helpers'
include { checkGroupsAgainstInputs } from '../../lib/helpers'
include { asBool             } from '../../lib/helpers'

workflow ASSEMBLE_CONTIGS {

    take:
    host_idx        // bwa-mem2 host index; used only with --assembly_reads nonhost
    human_idx       // minimap2 human index; likewise
    screen_host_fa  // host assemblies for the screen index (ignored with --screen_idx)
    screen_human_fa // human genome for the screen index (ignored with --screen_idx)

    main:
    def rows = resolveInputs()
    if( params.coassembly_groups )
        checkGroupsAgainstInputs( rows*.first() )
    rows_ch  = channel.fromList( rows )
    reads_ch = rows_ch.map { sample, r1, r2, _acc, _source -> tuple(sample, r1, r2) }

    rows_ch
        .map { sample, _r1, _r2, acc, source -> "${sample}\t${acc}\t${source}\n" }
        .collectFile( name: 'sample_accession_map.tsv', storeDir: "${params.outdir}/15_contig_summary",
                      seed: "sample_code\trun_accession\tsource\n", sort: true )

    SUBSAMPLE_TRIM( reads_ch )

    if( params.assembly_reads == 'nonhost' ) {
        HOST_REMOVAL(  SUBSAMPLE_TRIM.out.trimmed, host_idx )
        HUMAN_REMOVAL( HOST_REMOVAL.out.nohost,    human_idx )
        to_assemble = HUMAN_REMOVAL.out.nonhost
    }
    else {
        to_assemble = SUBSAMPLE_TRIM.out.trimmed
    }

    contigs     = channel.empty()
    input_stats = channel.empty()

    if( asBool(params.per_sample_assembly) ) {
        MEGAHIT( to_assemble.map { sample, r1, r2 -> tuple(sample, [sample], [r1], [r2]) } )
        contigs     = contigs.mix( MEGAHIT.out.contigs )
        input_stats = input_stats.mix( MEGAHIT.out.input_stats )
    }

    if( params.coassembly_groups ) {
        def groups = coassemblyGroups()
        // groupTuple waits for every member. A member dropped upstream (failed
        // after its retries) is simply absent; <group>.megahit_input.tsv lists
        // the members that went in.
        grouped = to_assemble
            .filter { sample, _r1, _r2 -> groups.containsKey(sample) }
            .map    { sample, r1, r2 -> tuple(groups[sample], sample, r1, r2) }
            .groupTuple()
            // Order members by sample name, keeping each sample's two mates together.
            .map { group, samples, r1s, r2s ->
                def order = (0..<samples.size()).toList().sort { i -> samples[i] }
                tuple( group, order.collect { i -> samples[i] }, order.collect { i -> r1s[i] }, order.collect { i -> r2s[i] } )
            }
        MEGAHIT_COASSEMBLY( grouped )
        contigs     = contigs.mix( MEGAHIT_COASSEMBLY.out.contigs )
        input_stats = input_stats.mix( MEGAHIT_COASSEMBLY.out.input_stats )
    }

    if( params.screen_idx )
        screen_idx = channel.value( file(params.screen_idx, checkIfExists: true) )
    else
        screen_idx = BUILD_SCREEN_INDEX( screen_host_fa, screen_human_fa ).mmi

    CONTIG_SCREEN( contigs, screen_idx )

    quast_tables = channel.empty()
    if( asBool(params.run_quast) ) {
        // A unit CONTIG_SCREEN dropped has no nonhost file and drops out here too.
        QUAST( contigs.join( CONTIG_SCREEN.out.nonhost ) )
        quast_tables = QUAST.out.summary
    }

    CONTIG_SUMMARY(
        CONTIG_SCREEN.out.stats.collect(),
        input_stats.collect(),
        SUBSAMPLE_TRIM.out.qc.collect(),
        quast_tables.collect().ifEmpty( [] )
    )
}
