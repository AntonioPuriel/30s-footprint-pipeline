// Step 13: bigWig tracks for IGV, one per bedGraph
process BIGWIG {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::ucsc-bedgraphtobigwig=469'
    publishDir "${params.outdir}/06_tracks", mode: 'copy'

    input:
    tuple val(meta), path(bedgraphs)
    path sizes

    output:
    tuple val(meta), path("${meta.id}.*.bw"), emit: bigwig

    script:
    """
    for bg in ${bedgraphs}; do
        if [ -s "\$bg" ]; then
            bedGraphToBigWig "\$bg" ${sizes} "\${bg%.bedgraph}.bw"
        else
            echo "empty track, no bigWig: \$bg" >&2
        fi
    done
    """

    stub:
    """
    for bg in ${bedgraphs}; do
        touch "\${bg%.bedgraph}.bw"
    done
    """
}
