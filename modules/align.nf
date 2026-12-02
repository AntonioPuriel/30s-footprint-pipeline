// Step 9: end-to-end alignment to the genome. Only reads with MAPQ >=
// --min_mapq are kept. These BAM files are the ones kept in the results.
process ALIGN {
    tag "${meta.id}"
    label 'process_medium'
    conda 'bioconda::bowtie2=2.5.4 bioconda::samtools=1.21'
    publishDir "${params.outdir}/03_alignment", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    tuple val(index_name), path(index)

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "${meta.id}.alignment_report.txt",                             emit: report
    path "${meta.id}.alignment.metrics.tsv",                            emit: metrics
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | head -n1 | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    set -o pipefail
    bowtie2 \\
        --threads ${task.cpus} \\
        ${params.bowtie2_args} \\
        -x ${index}/${index_name} \\
        -U ${reads} \\
        2> ${meta.id}.alignment_report.txt \\
        | samtools view -b -q ${params.min_mapq} - \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam

    {
        echo
        echo "Kept with MAPQ >= ${params.min_mapq}:"
        samtools flagstat ${meta.id}.bam
    } >> ${meta.id}.alignment_report.txt

    kept=\$(samtools view -c ${meta.id}.bam)
    printf '%s\\t%s\\t%s\\n' ${meta.id} 4_aligned_mapq "\$kept" > ${meta.id}.alignment.metrics.tsv
    """

    stub:
    """
    touch ${meta.id}.bam ${meta.id}.bam.bai ${meta.id}.alignment_report.txt
    printf '%s\\t%s\\t%s\\n' ${meta.id} 4_aligned_mapq 0 > ${meta.id}.alignment.metrics.tsv
    """
}
