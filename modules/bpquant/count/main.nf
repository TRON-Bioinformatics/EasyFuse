process BPQUANT_COUNT {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9f0dd359c732bfbfcf7761d10646788752ea22091a1919b81c98734c15e4283/data' :
        'community.wave.seqera.io/library/bowtie2_bwa_samtools_pysam_pruned:2eef00c2c3fa13a8' }"

    input:
    tuple val(meta), path(bam), path(formatted_csv)

    output:
    tuple val(meta), path("${prefix}/quantification.tsv"), emit: counts
    path("versions.yml")                                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    mkdir -p ${prefix}

    bp_quant \\
        count \\
        --input ${bam} \\
        --seq_table ${formatted_csv} \\
        --output ${prefix} \\
        --bp_distance 10 \\
        --allow_mismatches \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    mkdir -p ${prefix}
    touch ${prefix}/quantification.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """
}
