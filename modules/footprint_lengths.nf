// Step 11: footprint length distribution of each library. After trimming,
// the length of the aligned read is the length of the footprint.
process FOOTPRINT_LENGTHS {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::samtools=1.21'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path "${meta.id}.lengths.tsv", emit: tsv

    script:
    """
    set -o pipefail
    printf 'sample\\tsubunit\\tgenotype\\tlength\\treads\\n' > ${meta.id}.lengths.tsv
    samtools view ${bam} \\
        | awk -v s=${meta.id} -v u=${meta.subunit} -v g=${meta.genotype} '
            { n[length(\$10)]++ }
            END { for (l in n) print s "\\t" u "\\t" g "\\t" l "\\t" n[l] }' \\
        | sort -k4,4n >> ${meta.id}.lengths.tsv
    """

    stub:
    """
    printf 'sample\\tsubunit\\tgenotype\\tlength\\treads\\n' > ${meta.id}.lengths.tsv
    """
}

// Mode, median and range of the lengths of each library, from the joined table
process LENGTH_SUMMARY {
    label 'process_low'
    publishDir "${params.outdir}/04_footprint_qc", mode: 'copy'

    input:
    path table

    output:
    path "footprint_lengths_report.txt", emit: report

    script:
    """
    {
        echo "Footprint lengths (step 11). Expected from Sharma & Anand 2019: 30S peak at ~14 nt (12-20 nt);"
        echo "70S populations around 15, 30 and 40 nt."
        echo
        printf 'sample\\tsubunit\\tgenotype\\treads\\tmode\\tmedian\\tmin\\tmax\\n'
        tail -n +2 ${table} | sort -k1,1 -k4,4n | awk -F'\\t' '
            function report() {
                half = total / 2; acc = 0; med = ""
                for (i = 1; i <= k; i++) { acc += c[i]; if (med == "" && acc >= half) med = len[i] }
                print id "\\t" su "\\t" ge "\\t" total "\\t" mode "\\t" med "\\t" len[1] "\\t" len[k]
            }
            \$1 != id { if (id != "") report(); id = \$1; su = \$2; ge = \$3; k = 0; total = 0; best = -1 }
            { k++; len[k] = \$4; c[k] = \$5; total += \$5; if (\$5 > best) { best = \$5; mode = \$4 } }
            END { if (id != "") report() }'
    } > footprint_lengths_report.txt
    """

    stub:
    """
    touch footprint_lengths_report.txt
    """
}
