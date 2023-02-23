/*
 * merge genome reference fasta with calibration genome fasta
 */
process MIX_FASTA {
    tag "$fasta_reference.simpleName"
    label 'process_single'

    conda "bioconda::bioawk=1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bioawk:1.0--h5bf99c6_6':
        'quay.io/biocontainers/bioawk:1.0--h5bf99c6_6' }"

    input:
    path fasta_reference
    path fasta_calibration

    output:
    path "*_mixed.fasta", emit: fasta
    path "versions.yml"           , emit: versions

    script:
    """

    # rename calib chr
    cat ${fasta_calibration} | sed 's/>/>calib_/g' > fasta_calib.fasta

    # concat genomes
    cat ${fasta_reference} fasta_calib.fasta > \
      ${fasta_reference.simpleName}_mixed.fasta
    

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioawk: 1.0
    END_VERSIONS

    """
}
