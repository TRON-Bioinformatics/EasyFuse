process MERGE_DATA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/79/796c2d0f22be8bd23bf91dd74661318db5545bc15c4ec63fd1207c95b2d5d22c/data' :
        'community.wave.seqera.io/library/python:3.8.0--5e0e57f6a223cdda' }"

    input:
    tuple val(meta),
          path(detected_fusions),
          path(annot_fusions_csv),
          path(annot_fusions_csv_debug),
          path(annot_fusions_fasta),
          path(counts),
          path(read_stats)
    val(fusion_tools)
    val(prot_seq_fasta)

    output:
    tuple val(meta), path("fusions.csv")                    , emit: merged_results
    tuple val(meta), path("fusions.protein_sequences.fasta"), optional: true, emit: protein_sequences

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def tools = []
    if (fusion_tools.run_fusioncatcher) tools.add('fusioncatcher')
    if (fusion_tools.run_starfusion)    tools.add('starfusion')
    if (fusion_tools.run_arriba)        tools.add('arriba')
    def tools_list = tools.join(',') ?: ''

    def prot_fasta = prot_seq_fasta ? ' --protein_sequence_fasta' : ''

    """
    merge_data.py \\
        --detected_fusions ${detected_fusions} \\
        --context_seqs ${annot_fusions_csv} \\
        --requant_counts ${counts} \\
        --read_stats ${read_stats} \\
        -o fusions.csv \\
        --fusion_tools ${tools_list} \\
        ${prot_fasta} \\
        ${args}
    """

    stub:

    """
    touch fusions.csv
    touch fusions.protein_sequences.fasta
    """
}
