include { BAM_SORT_SAMTOOLS  } from '../nf-core/bam_sort_samtools'

workflow SAMTOOLS_SPLIT {
    take:
    bam

    main:
    SAMTOOLS_SPLIT_F(bam)
    SAMTOOLS_SPLIT_R(bam)
    SAMTOOLS_SPLIT_F.out.bam
        .mix(
            SAMTOOLS_SPLIT_R.out.bam
        )
        .set{ split_bam_intermediate }


    if (params.merge_calib == true) {
        split_bam_intermediate
            .groupTuple()
            .multiMap{
                it ->
                a: [ it[1][0], it[2][0], it[2][1] ]
                b: [ it[1][1], it[2][1], it[2][0] ]
            }.set { split_bam_combination }
        MERGE_CALIB(
            split_bam_combination.a.mix(
                split_bam_combination.b
            )
        )
        MERGE_CALIB.out.bam
            .set{ split_bam }
    } else {
        split_bam_intermediate.map{
            it -> [
                it[1],
                it[2]
            ]
        }
        .set{ split_bam }
    }
    BAM_SORT_SAMTOOLS(split_bam)

    SAMTOOLS_SPLIT_F.out.versions
        .mix(SAMTOOLS_SPLIT_R.out.versions)
        .set{ ch_versions }

    emit:
    bam      = BAM_SORT_SAMTOOLS.out.bam      // channel: [ val(meta), [ bam ] ]
    bai      = BAM_SORT_SAMTOOLS.out.bai      // channel: [ val(meta), [ bai ] ]
    stats    = BAM_SORT_SAMTOOLS.out.stats    // channel: [ val(meta), [ stats ] ]
    flagstat = BAM_SORT_SAMTOOLS.out.flagstat // channel: [ val(meta), [ flagstat ] ]
    idxstats = BAM_SORT_SAMTOOLS.out.idxstats // channel: [ val(meta), [ idxstats ] ]
    versions = ch_versions
}

process SAMTOOLS_SPLIT_R {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.16.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.16.1--h6899075_1' :
        'quay.io/biocontainers/samtools:1.16.1--h6899075_1' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta.id), val(new_meta), path("*_R.bam"), emit: bam
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    new_meta = [id: "${meta.id}_R", single_end: meta.single_end, antibody: meta.antibody, control:"${meta.control}_R", strand:"R"]
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # code from https://josephcckuo.wordpress.com/2016/11/18/splitting-reads-in-a-bam-file-by-strands/
    # Forward strand.
    #
    # 1. alignments of the second in pair if they map to the forward strand
    # 2. alignments of the first in pair if they map to the reverse strand
    #
    # 0x1 - paired
    # 0x2 - properly paired
    # 0x20 - partner on reverse strand
    # 0x40 - read one
    # FLAGs 0x1 + 0x2 + 0x20 + 0x40 = 0x63 = 99 in decimal
    samtools view -bh -f 99 ${bam} > ${bam.simpleName}_R1.bam
    samtools index ${bam.simpleName}_R1.bam
    # 0x1 - paired
    # 0x2 - properly paired
    # 0x10 - on reverse strand
    # 0x80 - read two
    # FLAGs 0x1 + 0x2 + 0x10 + 0x80 = 0x93 = 147 in decimal
    samtools view -bh -f 147 ${bam} > ${bam.simpleName}_R2.bam
    samtools index ${bam.simpleName}_R2.bam

    #
    # Combine alignments that originate on the forward strand.
    #
    samtools merge -f ${bam.simpleName}_R.bam ${bam.simpleName}_R1.bam ${bam.simpleName}_R2.bam
    samtools index ${bam.simpleName}_R.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}

process SAMTOOLS_SPLIT_F {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.16.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.16.1--h6899075_1' :
        'quay.io/biocontainers/samtools:1.16.1--h6899075_1' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta.id), val(new_meta), path("*_F.bam"), emit: bam
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    new_meta = [id: "${meta.id}_F", single_end: meta.single_end, antibody: meta.antibody, control:"${meta.control}_F", strand:"F"]
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Reverse strand
    #
    # 1. alignments of the second in pair if they map to the reverse strand
    # 2. alignments of the first in pair if they map to the forward strand
    #

    # 0x1 - paired
    # 0x2 - properly paired
    # 0x10 - reverse strand
    # 0x40 - read one
    # FLAGs 0x1 + 0x2 + 0x10 + 0x40 = 0x53 = 83 in decimal
    samtools view -bh -f 83 ${bam} > ${bam.simpleName}_F1.bam
    samtools index ${bam.simpleName}_F1.bam
    # 0x1 - paired
    # 0x2 - properly paired
    # 0x30 - partner on reverse strand
    # 0x80 - read two
    # FLAGs 0x1 + 0x2 + 0x20 + 0x80 = 0xA3 = 163 in decimal
    samtools view -bh -f 163 ${bam} > ${bam.simpleName}_F2.bam
    samtools index ${bam.simpleName}_F2.bam

    #
    # Combine alignments that originate on the reverse strand.
    #
    samtools merge -f ${bam.simpleName}_F.bam ${bam.simpleName}_F1.bam ${bam.simpleName}_F2.bam
    samtools index ${bam.simpleName}_F.bam


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}

process MERGE_CALIB {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.16.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.16.1--h6899075_1' :
        'quay.io/biocontainers/samtools:1.16.1--h6899075_1' }"

    input:
    tuple val(meta), path(bam), path(bam_comp)

    output:
    tuple val(meta), path(bam), emit: bam
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mv ${bam} raw_${bam}

    samtools index ${bam_comp}
    samtools view -H ${bam_comp} \\
        | grep "calib_" \\
        | sed -E 's/.*(calib_\\S+)\\s*LN.*/\\1/g' \\
        | xargs -I % samtools view -b ${bam_comp} % -o %.bam

    samtools merge -f ${bam} raw_${bam} calib_*.bam
    samtools index ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}

