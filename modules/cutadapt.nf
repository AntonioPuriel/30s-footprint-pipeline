// Step 7: adapter and quality trimming. Reads shorter than --min_length
// after trimming are dropped.
process CUTADAPT {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::cutadapt=4.9'
    publishDir "${params.outdir}/01_trimming", mode: 'copy', pattern: '*_report.txt'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.trimmed.fastq.gz"), emit: reads
    path "${meta.id}.trimming_report.txt",                 emit: report
    path "${meta.id}.trimming.metrics.tsv",                emit: metrics
    tuple val("${task.process}"), val('cutadapt'), eval("cutadapt --version 2>/dev/null || true"), topic: versions

    script:
    def max_length = params.max_length ? "--maximum-length ${params.max_length}" : ''
    def cut_5p     = params.trim_5p ? "--cut ${params.trim_5p}" : ''
    """
    cutadapt \\
        --cores ${task.cpus} \\
        --adapter ${params.adapter} \\
        ${cut_5p} \\
        --quality-cutoff ${params.trim_quality} \\
        --trim-n \\
        --minimum-length ${params.min_length} \\
        ${max_length} \\
        --output ${meta.id}.trimmed.fastq.gz \\
        ${fastq} > ${meta.id}.trimming_report.txt

    raw=\$(zcat -f ${fastq} | awk 'END { print NR / 4 }')
    kept=\$(zcat ${meta.id}.trimmed.fastq.gz | awk 'END { print NR / 4 }')
    printf '%s\\t%s\\t%s\\n' ${meta.id} 1_raw "\$raw" ${meta.id} 2_trimmed "\$kept" > ${meta.id}.trimming.metrics.tsv
    """

    stub:
    """
    echo -n | gzip > ${meta.id}.trimmed.fastq.gz
    touch ${meta.id}.trimming_report.txt
    printf '%s\\t%s\\t%s\\n' ${meta.id} 1_raw 0 ${meta.id} 2_trimmed 0 > ${meta.id}.trimming.metrics.tsv
    """
}
