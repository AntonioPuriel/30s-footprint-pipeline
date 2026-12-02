// Step 12: per-strand pileups of the 5' ends, the 3' ends and the full
// footprint (coverage), as bedGraph. Raw counts: no normalisation yet.
process PILEUP {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::bedtools=2.31.1'
    publishDir "${params.outdir}/05_pileup", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.*.bedgraph"), emit: bedgraph
    path "${meta.id}.pileup_report.txt",            emit: report
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    set -o pipefail
    for strand in + -; do
        if [ "\$strand" = "+" ]; then name=plus; else name=minus; fi
        bedtools genomecov -ibam ${bam} -bg -5 -strand \$strand | sort -k1,1 -k2,2n > ${meta.id}.5p.\$name.bedgraph
        bedtools genomecov -ibam ${bam} -bg -3 -strand \$strand | sort -k1,1 -k2,2n > ${meta.id}.3p.\$name.bedgraph
        bedtools genomecov -ibam ${bam} -bg    -strand \$strand | sort -k1,1 -k2,2n > ${meta.id}.cov.\$name.bedgraph
    done

    {
        echo "Pileups of ${meta.id} (step 12): signal summed over each track"
        echo "(5p and 3p: number of reads; cov: aligned bases)"
        for f in ${meta.id}.*.bedgraph; do
            printf '%s\\t%s\\n' "\$f" "\$(awk '{ s += (\$3 - \$2) * \$4 } END { print s + 0 }' "\$f")"
        done
    } > ${meta.id}.pileup_report.txt
    """

    stub:
    """
    for track in 5p 3p cov; do
        touch ${meta.id}.\$track.plus.bedgraph ${meta.id}.\$track.minus.bedgraph
    done
    touch ${meta.id}.pileup_report.txt
    """
}
