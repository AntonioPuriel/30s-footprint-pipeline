// Step 14: windows around the annotated start codons, and the reads that
// fall in them. Position 0 is the first base of the start codon.

// One window per CDS: --window_upstream nt upstream, --window_downstream nt downstream
process START_WINDOWS {
    label 'process_low'
    publishDir "${params.outdir}/07_start_windows", mode: 'copy'

    input:
    path sizes
    path gff
    path awk_script // bin/start_windows.awk

    output:
    path "start_windows.bed", emit: bed

    script:
    """
    awk -v up=${params.window_upstream} -v down=${params.window_downstream} \\
        -f ${awk_script} ${sizes} ${gff} \\
        | sort -k1,1 -k2,2n > start_windows.bed
    if [ ! -s start_windows.bed ]; then
        echo "No CDS in ${gff}" >&2
        exit 1
    fi
    """

    stub:
    """
    touch start_windows.bed
    """
}

// Per-read table, reads per gene and region, and the metagene tables
process READ_TABLE {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::bedtools=2.31.1'
    publishDir "${params.outdir}/07_start_windows/per_sample", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path windows
    path awk_script // bin/read_table.awk

    output:
    tuple val(meta), path("${meta.id}.reads_at_starts.tsv.gz"), emit: reads
    path "${meta.id}.gene_regions.tsv",       emit: regions
    path "${meta.id}.metagene_5p.tsv",        emit: metagene_5p
    path "${meta.id}.metagene_3p.tsv",        emit: metagene_3p
    path "${meta.id}.ends_2d.tsv",            emit: ends_2d
    path "${meta.id}.start_windows.metrics.tsv", emit: metrics

    script:
    """
    set -o pipefail
    bedtools bamtobed -i ${bam} \\
        | bedtools intersect -a stdin -b ${windows} -s -wa -wb \\
        | awk -v sample=${meta.id} -v subunit=${meta.subunit} -v genotype=${meta.genotype} \\
              -v up=${params.window_upstream} -v down=${params.window_downstream} \\
              -v prefix=${meta.id} -f ${awk_script} \\
        > ${meta.id}.start_windows.metrics.tsv
    gzip ${meta.id}.reads_at_starts.tsv
    """

    stub:
    """
    echo -n | gzip > ${meta.id}.reads_at_starts.tsv.gz
    printf 'sample\\tsubunit\\tgenotype\\tlocus_tag\\tgene\\tFarUTR\\tPreStart\\tStart\\tORF\\n' > ${meta.id}.gene_regions.tsv
    for t in metagene_5p metagene_3p; do
        printf 'sample\\tsubunit\\tgenotype\\tlength\\toffset\\treads\\n' > ${meta.id}.\$t.tsv
    done
    printf 'sample\\tsubunit\\tgenotype\\tend5\\tend3\\treads\\n' > ${meta.id}.ends_2d.tsv
    printf '%s\\treads_in_windows\\t0\\n' ${meta.id} > ${meta.id}.start_windows.metrics.tsv
    """
}
