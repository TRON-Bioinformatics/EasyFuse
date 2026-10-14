process BPQUANT_CSV2FASTA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9f0dd359c732bfbfcf7761d10646788752ea22091a1919b81c98734c15e4283/data' :
        'community.wave.seqera.io/library/bowtie2_bwa_samtools_pysam_pruned:2eef00c2c3fa13a8' }"

    input:
    tuple val(meta), path(formatted_csv)

    output:
    tuple val(meta), path("${prefix}_seq_table.fasta"), emit: formatted_fasta
    path("versions.yml")                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    bp_quant \\
        csv2fasta \\
        --input_csv ${formatted_csv} \\
	    --output_fasta ${prefix}_seq_table.fasta \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bp_quant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}_seq_table.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bp_quant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """
}
