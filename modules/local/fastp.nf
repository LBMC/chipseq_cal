version = "0.23.2--h5f740d0_3"
container_url = "quay.io/biocontainers/fastp:${version}"

params.fastp_protocol = "accel_1splus"

params.fastp = ""
params.fastp_out = ""
workflow FASTP {
    take:
        fastq

    main:
    switch(params.fastp_protocol) {
        case "accel_1splus":
            FASTP_ACCEL_1SPLUS(fastq)
            FASTP_ACCEL_1SPLUS.out.html.set{res_html}
            FASTP_ACCEL_1SPLUS.out.reads.set{res_reads}
            FASTP_ACCEL_1SPLUS.out.report.set{res_report}
            FASTP_ACCEL_1SPLUS.out.versions.set{res_versions}
        break;
        default:
            FASTP_DEFAULT(fastq)
            FASTP_DEFAULT.out.html.set{res_html}
            FASTP_DEFAULT.out.reads.set{res_reads}
            FASTP_DEFAULT.out.report.set{res_report}
            FASTP_DEFAULT.out.versions.set{res_versions}
        break;
    }
    emit:
        reads = res_reads
        html = res_html
        report = res_report
        versions = res_versions
}

process FASTP_DEFAULT {
    container = "${container_url}"
    label "big_mem_multi_cpus"
    tag "$meta.id"
    if (params.fastp_out != "") {
        publishDir "results/${params.fastp_out}", mode: 'copy'
    }

    input:
    tuple val(meta), path(reads)

    output:
        tuple val(meta), path("*_trim.fastq.gz"), emit: reads
        tuple val(meta), path("${meta.id}_fastp.html"), emit: html
        tuple val(meta), path("${meta.id}_fastp.json"), emit: report
        path "versions.yml"                     , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (reads.size() == 2)
    """
    fastp --thread ${task.cpus} \
        --qualified_quality_phred 20 \
        --disable_length_filtering \
        --detect_adapter_for_pe \
        ${params.fastp} \
        --in1 ${reads[0]} \
        --in2 ${reads[1]} \
        --out1 ${prefix}_R1_trim.fastq.gz \
        --out2 ${prefix}_R2_trim.fastq.gz \
        --html ${prefix}_fastp.html \
        --json ${prefix}_fastp.json \
        --report_title ${prefix} 2>&1 > report.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e "s/fastp //g")
    END_VERSIONS
    """
    else
    """
    fastp --thread ${task.cpus} \
        --qualified_quality_phred 20 \
        --disable_length_filtering \
        --detect_adapter_for_pe \
        ${params.fastp} \
        --in1 ${reads[0]} \
        --out1 ${prefix}_trim.fastq.gz \
        --html ${prefix}_fastp.html \
        --json ${prefix}_fastp.json \
        --report_title ${prefix} 2>&1 > report.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e "s/fastp //g")
    END_VERSIONS
    """
}

process FASTP_ACCEL_1SPLUS {
    container = "${container_url}"
    label "big_mem_multi_cpus"
    tag "$meta.id"
    if (params.fastp_out != "") {
        publishDir "results/${params.fastp_out}", mode: 'copy'
    }

    input:
    tuple val(meta), path(reads)

    output:
        tuple val(meta), path("*_trim.fastq.gz"), emit: reads 
        tuple val(meta), path("${meta.id}_fastp.html"), emit: html
        tuple val(meta), path("${meta.id}_fastp.json"), emit: report
        path "versions.yml"                     , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (reads.size() == 2)
    """
    fastp --thread ${task.cpus} \
        --disable_quality_filtering \
        --disable_length_filtering \
        --disable_trim_poly_g \
        --detect_adapter_for_pe \
        --stdout \
        --in1 ${reads[0]} \
        --in2 ${reads[1]} 2> /dev/null | \
        fastp --thread ${task.cpus} \
            --stdin \
            --interleaved_in \
            --trim_front1=10 \
            --trim_front2=10 \
            --disable_adapter_trimming \
            --qualified_quality_phred 20 \
            --disable_length_filtering \
            --detect_adapter_for_pe \
            ${params.fastp} \
            --out1 ${prefix}_R1_trim.fastq.gz \
            --out2 ${prefix}_R2_trim.fastq.gz \
            --html ${prefix}_fastp.html \
            --json ${prefix}_fastp.json \
            --report_title ${prefix} 2>&1 > report.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e "s/fastp //g")
    END_VERSIONS
    """
    else
    """
    fastp --thread ${task.cpus} \
        --disable_quality_filtering \
        --disable_length_filtering \
        --disable_trim_poly_g \
        --detect_adapter_for_pe \
        --stdout \
        --in1 ${reads[0]} 2> /dev/null    | \
        fastp --thread ${task.cpus} \
            --disable_adapter_trimming \
            --stdin \
            --trim_front1=10 \
            --qualified_quality_phred 20 \
            --disable_length_filtering \
            --detect_adapter_for_pe \
            ${params.fastp} \
            --out1 ${prefix}_trim.fastq.gz \
            --html ${prefix}_fastp.html \
            --json ${prefix}_fastp.json \
            --report_title ${prefix} 2>&1 > report.txt
            
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e "s/fastp //g")
    END_VERSIONS
    """
}
