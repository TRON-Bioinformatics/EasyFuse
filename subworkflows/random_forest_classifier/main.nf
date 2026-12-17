//
// EasyFuse: RANDOM_FOREST_CLASSIFIER - run the random forest classifier on detected fusions to get a set of pass fusion detections
//
//

include { PREDICTION } from '../../modules/prediction/main'

workflow RANDOM_FOREST_CLASSIFIER {

    take:
    ch_merged_results         // channel: [ val(meta), [ merged_fusions ] ]
    ch_prediction_model       // channel: [prediction_model]
    ch_model_threshold        // channel: [val(threshold)]
    ch_protein_sequence_fasta // channel: [val(protein_sequence_fasta)]

    main:

    ch_versions = channel.empty()

    ch_prediction_input = ch_merged_results
                            .combine(ch_prediction_model)
                            .combine(ch_model_threshold)
    PREDICTION( ch_prediction_input, ch_protein_sequence_fasta )

    emit:

    predictions       = PREDICTION.out.predictions       // channel: [ val(meta), [ fusions.pass.csv ] ]
    protein_sequences = PREDICTION.out.protein_sequences // channel: [ val(meta), [ fusions.pass.protein_seq.fasta ] ]

    versions    = ch_versions                            // channel: [ versions.yml ]
}
