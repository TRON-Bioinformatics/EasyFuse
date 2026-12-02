process NO_FUSION_CALLS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("nofusions.csv"), emit: no_fusions

    script:
    """
    echo "No fusion calls were detected for sample ${meta.id}" > nofusions.csv
    """
}