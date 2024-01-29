/*
 * normalize bam file
 */
process BAM_CALIB {
    tag "$meta_ref.id"
    label 'process_high_memory'

    container "lbmc/bamcalib:0.1.5"

    input:
    tuple val(meta_ref), path(ip_bam), val(meta_cal), path(wce_bam)

    output:
    tuple val(meta_ref), path("*_ip.bigwig"), emit: bigwig_ip
    tuple val(meta_cal), path("*_wce.bigwig"), emit: bigwig_wce
    tuple val(meta_ref), path("*_ip.OR.bigwig"), emit: bigwig_ip_OR, optional: true
    tuple val(meta_cal), path("*_wce.OR.bigwig"), emit: bigwig_wce_OR, optional: true
    path "versions.yml"           , emit: versions

    script:
    def args = task.ext.args ?: ''
    def classical_OR = params.classical_OR ? '--intermediate-bigwig' : ''
    """

    bamcalib \
        $args \
        -i ${ip_bam} \
        -w ${wce_bam} \
        --bigwig-ip ${ip_bam.simpleName}_ip.bigwig \
        --bigwig-wce ${wce_bam.simpleName}_wce.bigwig \
        ${classical_OR}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bam_calib: \$(echo \$(bamcalib --version 2>&1))
    END_VERSIONS
    """
}
