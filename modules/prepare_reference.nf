// Chromosome sizes and the sequences removed before alignment (step 8): the
// GFF features of the types in --remove_biotypes and the genes named in
// --remove_genes, with a table that describes each of them (contaminants.tsv).
process PREPARE_REFERENCE {
    label 'process_low'
    conda 'bioconda::samtools=1.21 bioconda::bedtools=2.31.1'
    publishDir "${params.outdir}/00_reference", mode: 'copy', pattern: '{chrom.sizes,contaminants.*,reference_report.txt}'

    input:
    path fasta
    path gff
    path awk_script // bin/contaminants.awk

    output:
    path "chrom.sizes",          emit: sizes
    path "contaminants.fa",      emit: contaminants
    path "contaminants.bed",     emit: bed
    path "contaminants.tsv",     emit: table
    path "reference_report.txt", emit: report
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | head -n1 | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    samtools faidx ${fasta}
    cut -f1,2 ${fasta}.fai > chrom.sizes

    awk -v types='${params.remove_biotypes}' -v genes='${params.remove_genes}' \\
        -v table=contaminants.tsv -f ${awk_script} ${gff} > contaminants.bed
    if [ ! -s contaminants.bed ]; then
        echo "No features of type '${params.remove_biotypes}' nor genes '${params.remove_genes}' in ${gff}" >&2
        exit 1
    fi
    bedtools getfasta -s -nameOnly -fi ${fasta} -bed contaminants.bed > contaminants.fa

    {
        echo "Reference"
        echo "genome     : ${fasta}"
        echo "annotation : ${gff}"
        echo
        echo "Sequences (name, length):"
        cat chrom.sizes
        echo
        echo "Removed before alignment (--remove_biotypes ${params.remove_biotypes}, --remove_genes ${params.remove_genes}):"
        tail -n +2 contaminants.tsv | cut -f2 | sort | uniq -c
        echo "total bases: \$(awk '{ s += \$3 - \$2 } END { print s }' contaminants.bed)"
    } > reference_report.txt
    """

    stub:
    """
    touch chrom.sizes contaminants.fa contaminants.bed reference_report.txt
    printf 'feature\\ttype\\tgene\\tproduct\\tnote\\tlocus_tag\\n' > contaminants.tsv
    """
}
