nextflow.enable.types = true

/*
    Genotype mitochondrial variants
*/

//// import modules
include { NUMT_MASK                                              } from '../modules/numt_mask/numt_mask'
include { REALIGN_MITO                                           } from '../modules/realign_mito/realign_mito'
include { REALIGN_MITO as REALIGN_MITO_SHIFTED                   } from '../modules/realign_mito/realign_mito'
include { CONSENSUS_MITO                                         } from '../modules/consensus_mito/consensus_mito'
include { MERGE_MITO_CONSENSUS                                   } from '../modules/merge_mito_consensus/merge_mito_consensus'

// Import record types
include {
    SampleCram
    PreparedGenome
    PreparedMito
    MitoConsensus
} from '../types'

workflow MITO_GENOTYPING {

    take:
    sample_cram: Channel<SampleCram>
    genome: Value<PreparedGenome>
    mito: Value<PreparedMito>

    main: 

    /*
    * Identify putative NUMT regions in the nuclear genome.
    */

    numt_bed = NUMT_MASK(
        genome,
        mito
    )

    /*
    * Realign reads to the original and shifted mitochondrial references.
    *
    * Both calls recruit reads using the original mitochondrial interval,
    * but use different alignment targets.
    */

    original_mito_crams = REALIGN_MITO(
        sample_cram,
        genome,
        mito,
        numt_bed,
        false
    )

    shifted_mito_crams = REALIGN_MITO_SHIFTED(
        sample_cram,
        genome,
        mito,
        numt_bed,
        true
    )

    /*
    NEW CALLING APPROACH
    * Pair original and shifted mitochondrial CRAMs by sample.
    */

    paired_mito_crams = original_mito_crams
        .map { s ->
            record(
                sample: s.sample,
                original_cram: s.cram,
                original_crai: s.crai
            )
        }
        .join(
            shifted_mito_crams.map { s ->
                record(
                    sample: s.sample,
                    shifted_cram: s.cram,
                    shifted_crai: s.crai
                )
            },
            by: 'sample'
        )
    /*
    * Generate independent per-sample mitochondrial consensus.
    */

    mito_consensus = CONSENSUS_MITO(
        paired_mito_crams,
        mito.map { prepared ->
            record(
                mito_genome: prepared.mito_genome,
                shifted_mito_genome: prepared.shifted_mito_genome
            )
        }
    )

    /*
    * Merge individual mitochondrial consensus sequences.
    */

    mito_consensus_collected = mito_consensus
        .collect()
        .map { results ->

            def ordered = results.toSorted { r -> r.sample }

            record(
                consensus_fastas: ordered.collect { r ->
                    r.consensus_fasta
                },
                qc_files: ordered.collect { r ->
                    r.qc
                }
            )
        }

    mito_consensus_merged = MERGE_MITO_CONSENSUS(
        mito_consensus_collected
    )

    emit:
    mito_consensus: Value<MitoConsensus> = mito_consensus_merged
    numt_bed: Value<Path> = numt_bed
}