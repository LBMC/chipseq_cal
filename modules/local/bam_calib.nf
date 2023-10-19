/*
 * normalize bam file
 */
process BAM_CALIB {
    tag "$meta_ref.id"
    label 'process_single'

    container "lbmc/bamcalib:0.1.5"

    input:
    tuple val(meta_ref), path(ip_bam), val(meta_cal), path(wce_bam)

    output:
    tuple val(meta_ref), path("*_ip.bigwig"), emit: bigwig_ip
    tuple val(meta_cal), path("*_wce.bigwig"), emit: bigwig_wce
    tuple val(meta_cal), path("*OR.bigwig"), emit: bigwig_OR, optional: true
    tuple val(meta_cal), path("*.bamcalib.log"), emit: bamcalib_log, optional: true
    path "versions.yml"           , emit: versions

    script:
    def args = task.ext.args ?: ''
    """

    bamcalib \
        $args \
        -i ${ip_bam} \
        -w ${wce_bam} \
        --bigwig-ip ${ip_bam.simpleName}_ip.bigwig \
        --bigwig-wce ${wce_bam.simpleName}_wce.bigwig \
        > ${ip_bam.simpleName}.bamcalib.log


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bam_calib: \$(echo \$(bamcalib --version 2>&1))
    END_VERSIONS
    """
}
