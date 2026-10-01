process BPQUANT_INDEX {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9f0dd359c732bfbfcf7761d10646788752ea22091a1919b81c98734c15e4283/data' :
        'community.wave.seqera.io/library/bowtie2_bwa_samtools_pysam_pruned:2eef00c2c3fa13a8' }"

    input:
    tuple val(meta), path(formatted_fasta)

    output:
    tuple val(meta), path("star_index"), emit: star_index
    path("versions.yml")               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    mkdir -p star_index

    bp_quant \\
        index \\
        -i ${formatted_fasta} \\
	    -o star_index \\
	    -t ${task.cpus} \\
	    -m star \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """

    stub:

    """
    mkdir -p star_index/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """
}
