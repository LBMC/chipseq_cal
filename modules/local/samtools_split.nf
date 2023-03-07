process SAMTOOLS_SPLIT {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.16.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.16.1--h6899075_1' :
        'quay.io/biocontainers/samtools:1.16.1--h6899075_1' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta_F), path("*_F.bam"), emit: bam_F
    tuple val(meta_R), path("*_R.bam"), emit: bam_R
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    meta_F = meta
    meta_F.id = "${meta.id.split('_')[0..-2].join('_')}F_${meta.id.split('_')[2]}"
    meta_R = meta
    meta_R.id = "${meta.id.split('_')[0..-2].join('_')}R_${meta.id.split('_')[2]}"
    if (meta.control != "") {
        meta_F.control = "${meta.control.split('_')[0..-2].join('_')}F_${meta.control.split('_')[2]}"
        meta_R.control = "${meta.control.split('_')[0..-2].join('_')}R_${meta.control.split('_')[2]}"
    }

    """
    samtools view -F 0x10 ${bam} -bh -o ${bam.simpleName}_F.bam
    samtools view -f 0x10 ${bam} -bh -o ${bam.simpleName}_R.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
