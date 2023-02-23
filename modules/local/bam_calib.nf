/*
 * normalize bam file
 */
process BAM_CALIB {
    tag "$ip_bam.simpleName"
    label 'process_single'

    container "lbmc/bamcalib:0.1.1"

    input:
    tuple val(meta_ref), path(ip_bam)
    /* tuple val(meta_cal), path(wce_bam) */

    output:
    tuple val(meta_ref), path("*.bigwig"), emit: bigwig 
    path "versions.yml"           , emit: versions

    script:
    """
    bamcalib -i ${ip_bam} -w ${ip_bam} -o ${ip_bam.simpleName}.bigwig


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bam_calib: \$(echo \$(bamcalib --version 2>&1))
    END_VERSIONS
    """
}
