/*
 * convert bigwig file to bam file
 */
process BIGWIG2BAM {
    tag "$bigwig.simpleName"
    label 'process_single'

    container "lbmc/bigwig2bam:0.1.2"

    input:
    tuple val(meta), path(bigwig)
    path fasta

    output:
    tuple val(meta), path("*.bam"), emit: bam
    path "versions.yml"           , emit: versions

    script:
    meta.single_end = true
    """

    bigwig2bam \
        --bigwig ${bigwig} \
        --fasta ${fasta} \
        --avoid-empty-bam \
        --output-bam ${bigwig.simpleName}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bigwig2bam: \$(echo \$(bigwig2bam --version 2>&1))
    END_VERSIONS
    """
}
