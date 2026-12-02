// Step 8: reads that align to the non-coding RNAs (rRNA, tRNA, ncRNA, ssrA...)
// are counted per feature and set aside; the rest go on to the genome
// alignment. Bowtie2 reports one alignment per read, so a multimapped read
// (repeated tRNA genes, the seven rRNA operons) is counted once, on one copy.
process REMOVE_RRNA {
    tag "${meta.id}"
    label 'process_medium'
    conda 'bioconda::bowtie2=2.5.4 bioconda::samtools=1.21'
    publishDir "${params.outdir}/02_rrna", mode: 'copy', pattern: '*_report.txt'
    publishDir "${params.outdir}/02_rrna/per_sample", mode: 'copy', pattern: '*.ncrna_counts.tsv'

    input:
    tuple val(meta), path(reads)
    tuple val(index_name), path(index)
    path table      // contaminants.tsv
    path awk_script // bin/ncrna_counts.awk

    output:
    tuple val(meta), path("${meta.id}.clean.fastq.gz"), emit: reads
    path "${meta.id}.rrna_report.txt",                  emit: report
    path "${meta.id}.rrna.metrics.tsv",                 emit: metrics
    path "${meta.id}.ncrna_counts.tsv",                 emit: counts

    script:
    """
    set -o pipefail
    bowtie2 \\
        --threads ${task.cpus} \\
        -x ${index}/${index_name} \\
        -U ${reads} \\
        --un-gz ${meta.id}.clean.fastq.gz \\
        2> ${meta.id}.rrna_report.txt \\
        | samtools view -F 4 - \\
        | cut -f3 \\
        | awk -v sample=${meta.id} -v subunit=${meta.subunit} -v genotype=${meta.genotype} \\
              -f ${awk_script} ${table} - \\
        > ${meta.id}.ncrna_counts.tsv

    {
        echo
        echo "Reads per type:"
        tail -n +2 ${meta.id}.ncrna_counts.tsv \\
            | awk -F'\\t' '{ s[\$5] += \$9 } END { for (t in s) print t "\\t" s[t] }' \\
            | sort
    } >> ${meta.id}.rrna_report.txt

    kept=\$(zcat ${meta.id}.clean.fastq.gz | awk 'END { print NR / 4 }')
    printf '%s\\t%s\\t%s\\n' ${meta.id} 3_not_rrna "\$kept" > ${meta.id}.rrna.metrics.tsv
    """

    stub:
    """
    echo -n | gzip > ${meta.id}.clean.fastq.gz
    touch ${meta.id}.rrna_report.txt
    printf '%s\\t%s\\t%s\\n' ${meta.id} 3_not_rrna 0 > ${meta.id}.rrna.metrics.tsv
    printf 'sample\\tsubunit\\tgenotype\\tfeature\\ttype\\tgene\\tproduct\\tnote\\treads\\n' > ${meta.id}.ncrna_counts.tsv
    """
}
