process PREDICTION {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fd/fde5e222dd64b9eadebe8ceb397a8b2f3ed92afc55d7f5ff85824eceece7b7e9/data' :
        'community.wave.seqera.io/library/r-base_r-optparse_r-randomforest_r-tidyverse:b6c2859feb55cb13' }"

    input:
    tuple val(meta), path(merged_results), path(pred_model), val(model_threshold)
    val(protein_sequence_fasta)

    output:
    tuple val(meta), path("fusions.pass.csv")                    , emit: predictions
    tuple val(meta), path("fusions.pass.protein_sequences.fasta"), optional: true, emit: protein_sequences

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    def prot_seq = protein_sequence_fasta ? '--protein_sequence_fasta' : ''

    """
    R_model_prediction.R \\
      --fusion_summary ${merged_results} \\
      --model_file ${pred_model} \\
      --prediction_threshold ${model_threshold} \\
      --output fusions.pass.csv \\
      ${prot_seq} \\
      ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch fusions.pass.csv
    touch fusions.pass.protein_sequences.fasta
    """
}
