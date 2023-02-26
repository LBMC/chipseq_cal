/*
 * convert bigwig file to bam file
 */
process BIGWIG2BAM {
    tag "$bigwig.simpleName"
    label 'process_single'

    container "lbmc/bigwig2bam:0.1.1"

    input:
    tuple val(meta), path(bigwig)
    path fasta
    /* tuple val(meta_cal), path(wce_bam) */

    output:
    tuple val(meta), path("*.bam"), emit: bam 
    path "versions.yml"           , emit: versions

    script:
    meta.single_end = true
    """

    bigwig2bam \
        --bigwig ${bigwig} \
        --fasta ${fasta} \
        --output-bam ${bigwig.simpleName}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bigwig2bam: \$(echo \$(bigwig2bam --version 2>&1))
    END_VERSIONS
    """
}
