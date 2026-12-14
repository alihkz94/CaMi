/*
 * =============================================================================
 * cami.nf — the top level workflow
 * -----------------------------------------------------------------------------
 * Selects the step and the mode, and connects the subworkflows.
 *
 *   --mode reads    (default) classify the reads: PROFILE_MICROBIOME
 *   --mode contigs  assemble each sample and screen the contigs: ASSEMBLE_CONTIGS
 *
 * REFERENCE and FETCH_BAM are the same in both modes. STATS reads the reads-mode
 * tables and is refused in the contigs mode (lib/helpers.nf::checkMode).
 *
 * Nextflow 26 uses a strict parser, which does not accept -entry with this
 * layout. The step is selected with --step instead.
 * =============================================================================
 */

include { PREPARE_REFERENCE  } from '../subworkflows/local/prepare_reference'
include { FETCH_BAM_ONLY     } from '../subworkflows/local/fetch_bam_only'
include { PROFILE_MICROBIOME } from '../subworkflows/local/profile_microbiome'
include { DOWNSTREAM_STATS   } from '../subworkflows/local/downstream_stats'
include { ASSEMBLE_CONTIGS   } from '../subworkflows/local/assemble_contigs'
include { checkLocation      } from '../lib/helpers'
include { existingHostIdx    } from '../lib/helpers'
include { screenFastas       } from '../lib/helpers'

workflow CAMI {

    main:
    checkLocation()

    if( params.step == 'REFERENCE' ) {
        PREPARE_REFERENCE()
    }
    else if( params.step == 'FETCH_BAM' ) {
        FETCH_BAM_ONLY( true )
    }
    else if( params.step == 'PROFILE' && params.mode == 'contigs' ) {
        // The host and human indexes are needed only when reads are filtered
        // before assembly; otherwise nothing should demand that they exist.
        def filtered = params.assembly_reads == 'nonhost'
        def fastas   = params.screen_idx ? [[], []] : screenFastas()
        ASSEMBLE_CONTIGS(
            channel.value( filtered ? existingHostIdx() : [] ),
            channel.value( filtered ? file(params.human_idx, checkIfExists: true) : [] ),
            channel.value( fastas[0] ),
            channel.value( fastas[1] )
        )
    }
    else if( params.step == 'PROFILE' ) {
        PROFILE_MICROBIOME(
            channel.value( existingHostIdx() ),
            channel.value( file(params.human_idx, checkIfExists: true) )
        )
    }
    else if( params.step == 'STATS' ) {
        // Reads what PROFILE has already written. Safe to run while PROFILE is
        // still going — it uses the finished samples and quarantines the rest.
        DOWNSTREAM_STATS()
    }
    else if( params.step == 'all' ) {
        ref = PREPARE_REFERENCE()
        FETCH_BAM_ONLY( false )
        if( params.mode == 'contigs' )
            ASSEMBLE_CONTIGS(
                ref.host, ref.human,
                params.screen_host_fa  ? channel.value( (params.screen_host_fa as String).split(',')*.trim().collect { f -> file(f, checkIfExists: true) } )
                                       : ref.host_fasta,
                params.screen_human_fa ? channel.value( file(params.screen_human_fa as String, checkIfExists: true) )
                                       : ref.human_fasta
            )
        else
            PROFILE_MICROBIOME( ref.host, ref.human )
        // STATS is deliberately NOT chained here. It is an analysis step whose
        // settings get revisited many times; running it automatically at the end
        // of a 5-day profiling run would only invite a rushed interpretation.
    }
    else {
        error "Unknown --step '${params.step}'. Use REFERENCE, FETCH_BAM, PROFILE, STATS or all."
    }
}
