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
          -f ${awk_script} ${genes} - \\
        > ${genotype}.urbs_sites.tsv 2> ${genotype}.urbs_metrics.tsv
    """

    stub:
    """
    printf 'genotype\\tlocus_tag\\tgene\\tstrand\\tstart_codon\\ttss\\tutr_length\\tsite_start\\tsite_end\\tpeak\\tpeak_coverage\\treads_30S\\treads_70S\\tstart_30S\\trpm_30S\\trpm_70S\\tratio_30S_70S\\tratio_site_start\\tregion\\tuRBS\\tp_position\\tq_position\\tp_label\\tq_label\\tuRBS_fdr\\n' > ${genotype}.urbs_sites.tsv
    printf '%s\\turbs\\t0\\n' ${genotype} > ${genotype}.urbs_metrics.tsv
    """
}
