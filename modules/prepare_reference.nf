// Chromosome sizes and the sequences removed before alignment (step 8):
// the GFF features of the types in --remove_biotypes.
process PREPARE_REFERENCE {
    label 'process_low'
    conda 'bioconda::samtools=1.21 bioconda::bedtools=2.31.1'
    publishDir "${params.outdir}/00_reference", mode: 'copy', pattern: '{chrom.sizes,contaminants.*,reference_report.txt}'

    input:
    path fasta
    path gff

    output:
    path "chrom.sizes",          emit: sizes
    path "contaminants.fa",      emit: contaminants
    path "contaminants.bed",     emit: bed
    path "reference_report.txt", emit: report
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | head -n1 | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    samtools faidx ${fasta}
    cut -f1,2 ${fasta}.fai > chrom.sizes

    awk -F'\\t' -v types='${params.remove_biotypes}' '
        BEGIN { n = split(types, t, ","); for (i = 1; i <= n; i++) want[t[i]] = 1 }
        !/^#/ && (\$3 in want) { print \$1 "\\t" \$4 - 1 "\\t" \$5 "\\t" \$3 "_" NR "\\t0\\t" \$7 }
    ' ${gff} > contaminants.bed
    if [ ! -s contaminants.bed ]; then
        echo "No features of type '${params.remove_biotypes}' in ${gff}" >&2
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
        echo "Removed before alignment (--remove_biotypes ${params.remove_biotypes}):"
        cut -f4 contaminants.bed | sed 's/_[0-9]*\$//' | sort | uniq -c
        echo "total bases: \$(awk '{ s += \$3 - \$2 } END { print s }' contaminants.bed)"
    } > reference_report.txt
    """

    stub:
    """
    touch chrom.sizes contaminants.fa contaminants.bed reference_report.txt
    """
}
