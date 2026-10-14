process BPQUANT_ALIGN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9f0dd359c732bfbfcf7761d10646788752ea22091a1919b81c98734c15e4283/data' :
        'community.wave.seqera.io/library/bowtie2_bwa_samtools_pysam_pruned:2eef00c2c3fa13a8' }"

    input:
    tuple val(meta), path(fastq1), path(fastq2), path(star_index, stageAs: "star_index/")

    output:
    tuple val(meta), path("${prefix}.sam")          , emit: bam
    tuple val(meta), path("${prefix}.Log.final.out"), emit: read_stats
    path("versions.yml")                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    bp_quant \\
        align \\
        -1 ${fastq1} \\
        -2 ${fastq2} \\
        -i ${star_index} \\
        -o . \\
        -t ${task.cpus} \\
        -m star \\
        ${args}

    mv Aligned.out.sam ${prefix}.sam
    mv Log.final.out ${prefix}.Log.final.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.sam
    touch ${prefix}.Log.final.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bpquant: \$(bp_quant -h | grep 'version' | cut -d ' ' -f3)
    END_VERSIONS
    """
}
