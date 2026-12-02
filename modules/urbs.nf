// Step 15: upstream 30S binding sites (uRBS), with the rule of the 30S-seq
// preprint: 30S >= Start of the same mRNA and 30S/70S >= 5.
// Empirical FDR of each site from permutations of the upstream reads.

// 5' region of each gene from the transcription start sites (--tss_gff)
process ASSIGN_TSS {
    label 'process_low'
    publishDir "${params.outdir}/08_urbs", mode: 'copy'

    input:
    path tss_gff
    path gff
    path windows    // start_windows.bed (step 14)
    path awk_script // bin/assign_tss.awk

    output:
    path "gene_tss.tsv",        emit: genes
    path "gene_tss_report.txt", emit: report

    script:
    """
    awk -v confidence='${params.tss_confidence}' -v utr_max=${params.utr_max} \\
        -f ${awk_script} ${tss_gff} ${gff} ${windows} \\
        > gene_tss.tsv 2> gene_tss_report.txt
    if [ \$(wc -l < gene_tss.tsv) -lt 2 ]; then
        echo "No gene got a TSS from ${tss_gff} (confidence ${params.tss_confidence}, within ${params.utr_max} nt)" >&2
        exit 1
    fi
    """

    stub:
    """
    printf 'locus_tag\\tgene\\tchrom\\tstrand\\tstart_codon\\ttss\\ttss_distance\\tutr_length\\ttss_name\\tconfidence\\tcut_by\\n' > gene_tss.tsv
    touch gene_tss_report.txt
    """
}

// One genotype: its 30S and 70S per-read tables (step 14) and their depths
process CALL_URBS {
    tag "${genotype}"
    label 'process_low'
    publishDir "${params.outdir}/08_urbs/per_genotype", mode: 'copy'

    input:
    tuple val(genotype), path(reads_30s), val(aligned_30s), path(reads_70s), val(aligned_70s)
    path genes      // gene_tss.tsv
    path awk_script // bin/call_urbs.awk

    output:
    path "${genotype}.urbs_sites.tsv",   emit: sites
    path "${genotype}.urbs_metrics.tsv", emit: metrics
    path "${genotype}.tested_genes.tsv", emit: tested

    script:
    """
    set -o pipefail
    { zcat ${reads_30s} | sed 's/^/30S\\t/'
      zcat ${reads_70s} | sed 's/^/70S\\t/'; } \\
    | awk -v genotype=${genotype} -v lib30=${aligned_30s} -v lib70=${aligned_70s} \\
          -v min_start=${params.urbs_min_start} -v min_site=${params.urbs_min_site} \\
          -v min_ratio=${params.urbs_min_ratio} -v peak_fraction=${params.urbs_peak_fraction} \\
          -v site_min=${params.urbs_site_min} -v site_max=${params.urbs_site_max} \\
          -v pseudocount=${params.urbs_pseudocount} \\
          -v permutations=${params.urbs_permutations} -v fdr_alpha=${params.urbs_fdr} -v seed=${params.urbs_seed} \\
          -v tested_file=${genotype}.tested_genes.tsv \\
          -f ${awk_script} ${genes} - \\
        > ${genotype}.urbs_sites.tsv 2> ${genotype}.urbs_metrics.tsv
    """

    stub:
    """
    printf 'genotype\\tlocus_tag\\tgene\\tstrand\\tstart_codon\\ttss\\tutr_length\\tsite_start\\tsite_end\\tpeak\\tpeak_coverage\\treads_30S\\treads_70S\\tstart_30S\\trpm_30S\\trpm_70S\\tratio_30S_70S\\tratio_site_start\\tregion\\tuRBS\\tp_position\\tq_position\\tp_label\\tq_label\\tuRBS_fdr\\n' > ${genotype}.urbs_sites.tsv
    printf '%s\\turbs\\t0\\n' ${genotype} > ${genotype}.urbs_metrics.tsv
    printf 'genotype\\tlocus_tag\\tgene\\tutr_length\\tstart_30S\\tsites\\n' > ${genotype}.tested_genes.tsv
    """
}

// Genotype comparison, part 1: the reference genotype brought to the depth of
// another one (30S and 70S separately) and its uRBS called again,
// `urbs_rarefy_reps` times: the uRBS the reference would show at that depth.
process RAREFY_URBS {
    tag "${genotype}"
    label 'process_medium'
    publishDir "${params.outdir}/08_urbs/genotypes", mode: 'copy'

    input:
    tuple val(genotype), val(aligned_30s), val(aligned_70s), val(reference), path(ref_30s), val(ref_aligned_30s), path(ref_70s), val(ref_aligned_70s)
    path genes       // gene_tss.tsv
    path downsample  // bin/downsample.awk
    path awk_script  // bin/call_urbs.awk

    output:
    path "${genotype}.rarefaction.tsv", emit: table

    script:
    """
    set -o pipefail
    p30=\$(awk -v a=${aligned_30s} -v b=${ref_aligned_30s} 'BEGIN { print a / b }')
    p70=\$(awk -v a=${aligned_70s} -v b=${ref_aligned_70s} 'BEGIN { print a / b }')
    printf 'reference\\tgenotype\\trep\\tgenes_tested\\turbs\\turbs_fdr\\n' > ${genotype}.rarefaction.tsv
    if awk -v a=\$p30 -v b=\$p70 'BEGIN { exit !(a >= 1 || b >= 1) }'; then
        echo "${genotype} is not shallower than ${reference} (30S \$p30, 70S \$p70): no rarefaction" >&2
        exit 0
    fi

    run_rep() {
        { zcat ${ref_30s} | sed 's/^/30S\\t/'
          zcat ${ref_70s} | sed 's/^/70S\\t/'; } \\
        | awk -v p30=\$p30 -v p70=\$p70 -v seed=\$((${params.urbs_seed} * 1000 + \$1)) -f ${downsample} \\
        | awk -v genotype=${reference} -v lib30=${aligned_30s} -v lib70=${aligned_70s} \\
              -v min_start=${params.urbs_min_start} -v min_site=${params.urbs_min_site} \\
              -v min_ratio=${params.urbs_min_ratio} -v peak_fraction=${params.urbs_peak_fraction} \\
              -v site_min=${params.urbs_site_min} -v site_max=${params.urbs_site_max} \\
              -v pseudocount=${params.urbs_pseudocount} \\
              -v permutations=${params.urbs_permutations} -v fdr_alpha=${params.urbs_fdr} -v seed=${params.urbs_seed} \\
              -f ${awk_script} ${genes} - \\
            > /dev/null 2> rep_\$1.metrics
    }

    # replicates in parallel, task.cpus at a time; each one is waited for, so a failure stops the task
    pids=""
    for r in \$(seq 1 ${params.urbs_rarefy_reps}); do
        run_rep \$r &
        pids="\$pids \$!"
        while [ "\$(jobs -rp | wc -l)" -ge ${task.cpus} ]; do sleep 1; done
    done
    for p in \$pids; do wait \$p; done

    for r in \$(seq 1 ${params.urbs_rarefy_reps}); do
        awk -v ref=${reference} -v g=${genotype} -v r=\$r 'BEGIN { OFS = "\\t" }
            { v[\$2] = \$3 }
            END {
                if (!("urbs_fdr" in v)) exit 1
                print ref, g, r, v["genes_tested"], v["urbs"], v["urbs_fdr"]
            }' rep_\$r.metrics >> ${genotype}.rarefaction.tsv
    done
    """

    stub:
    """
    printf 'reference\\tgenotype\\trep\\tgenes_tested\\turbs\\turbs_fdr\\n' > ${genotype}.rarefaction.tsv
    """
}

// Genotype comparison, part 2: the uRBS_fdr sites of the reference genotype,
// with their coordinates, counted in another genotype: site / Start and
// site / window, Fisher per site (descriptive: no replicates), sign test.
process COMPARE_SITES {
    tag "${genotype}"
    label 'process_low'
    publishDir "${params.outdir}/08_urbs/genotypes", mode: 'copy'

    input:
    tuple val(genotype), path(reads_30s), val(reference), path(ref_30s)
    path ref_sites   // <reference>.urbs_sites.tsv
    path awk_script  // bin/compare_sites.awk

    output:
    path "${genotype}.site_comparison.tsv",    emit: sites
    path "${genotype}.comparison_metrics.tsv", emit: metrics

    script:
    """
    set -o pipefail
    { zcat ${ref_30s}   | sed 's/^/ref\\t/'
      zcat ${reads_30s} | sed 's/^/mut\\t/'; } \\
    | awk -v reference=${reference} -v genotype=${genotype} -v min_reads=${params.urbs_compare_min_reads} \\
          -f ${awk_script} ${ref_sites} - \\
        > ${genotype}.site_comparison.tsv 2> ${genotype}.comparison_metrics.tsv
    """

    stub:
    """
    printf 'reference\\tgenotype\\tlocus_tag\\tgene\\tsite_start\\tsite_end\\tregion\\tref_site\\tref_start\\tref_window\\tmut_site\\tmut_start\\tmut_window\\tlog2_site_start\\tlog2_site_window\\tp_site_start\\tp_site_window\\n' > ${genotype}.site_comparison.tsv
    printf '%s\\treference_sites\\t0\\n' ${genotype} > ${genotype}.comparison_metrics.tsv
    """
}
