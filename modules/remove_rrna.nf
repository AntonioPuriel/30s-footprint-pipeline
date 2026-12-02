// Step 8: reads that align to rRNA (or to the other types in
// --remove_biotypes) are set aside; the rest go on to the genome alignment.
process REMOVE_RRNA {
    tag "${meta.id}"
    label 'process_medium'
    conda 'bioconda::bowtie2=2.5.4'
    publishDir "${params.outdir}/02_rrna", mode: 'copy', pattern: '*_report.txt'

    input:
    tuple val(meta), path(reads)
    tuple val(index_name), path(index)

    output:
    tuple val(meta), path("${meta.id}.clean.fastq.gz"), emit: reads
    path "${meta.id}.rrna_report.txt",                  emit: report
    path "${meta.id}.rrna.metrics.tsv",                 emit: metrics

    script:
    """
    bowtie2 \\
        --threads ${task.cpus} \\
        -x ${index}/${index_name} \\
        -U ${reads} \\
        --un-gz ${meta.id}.clean.fastq.gz \\
        > /dev/null 2> ${meta.id}.rrna_report.txt

    kept=\$(zcat ${meta.id}.clean.fastq.gz | awk 'END { print NR / 4 }')
    printf '%s\\t%s\\t%s\\n' ${meta.id} 3_not_rrna "\$kept" > ${meta.id}.rrna.metrics.tsv
    """

    stub:
    """
    echo -n | gzip > ${meta.id}.clean.fastq.gz
    touch ${meta.id}.rrna_report.txt
    printf '%s\\t%s\\t%s\\n' ${meta.id} 3_not_rrna 0 > ${meta.id}.rrna.metrics.tsv
    """
}
