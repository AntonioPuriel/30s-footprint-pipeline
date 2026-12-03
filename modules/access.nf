// Step 17: accessibility of the sites and of their anti-SD pairing, with
// ViennaRNA RNAplfold (local folding of each mRNA 5' region), against the
// background windows of step 16 and with a composition control.
// Step 17b: the start region of every tested gene, between groups of genes
// (with and without uRBS) and against the sites of the same mRNA.
process ACCESSIBILITY {
    label 'process_low'
    tag "seed ${seed}"
    // seed 1: the results (10_access); other seeds: only the summaries (seeds/seed_<n>)
    publishDir "${params.outdir}", mode: 'copy', saveAs: { fn ->
        seed == 1 ? "10_access/${fn}" : (fn in ['access_summary.tsv', 'start_summary.tsv'] ? "seeds/seed_${seed}/${fn}" : null)
    }
    conda 'bioconda::viennarna=2.7.0'

    input:
    path fasta        // genome
    path genes        // gene_tss.tsv (step 15)
    tuple val(seed), path(windows)  // usd_sites.tsv of one seed (step 16: sites, background windows, anti-SD duplexes)
    path tested       // tested_genes.tsv (step 15: every gene tested, all genotypes)
    path context_awk  // bin/access_context.awk
    path summary_awk  // bin/access_summary.awk
    path start_awk    // bin/access_start.awk

    output:
    tuple val(seed), path("access_sites.tsv"), emit: sites
    tuple val(seed), path("access_summary.tsv"), emit: summary
    path "contexts.tsv",       emit: contexts
    tuple val(seed), path("start_access.tsv"), emit: start
    path "site_vs_start.tsv",  emit: site_vs_start
    tuple val(seed), path("start_summary.tsv"),  emit: start_summary
    tuple val("${task.process}"), val('viennarna'), eval("RNAplfold --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    set -o pipefail
    awk -v flank=${params.access_flank} -v start_from=${params.access_start_from} -v table=contexts.tsv \\
        -f ${context_awk} ${fasta} ${genes} ${windows} ${tested} > contexts.fa
    # -u: the longest window or the start region; RNAplfold writes <locus_tag>_openen and _dp.ps per sequence
    span=\$(awk -F'\\t' -v s=\$(( ${params.access_start_to} - (${params.access_start_from}) + 1 )) \\
        'BEGIN { m = s } NR > 1 && \$8 - \$7 + 1 > m { m = \$8 - \$7 + 1 } END { print m + 0 }' ${windows})
    mkdir plfold
    (cd plfold && RNAplfold -W ${params.access_window} -L ${params.access_span} -u \$span -O < ../contexts.fa)
    rm -f plfold/*_dp.ps
    awk -f ${summary_awk} contexts.tsv ${windows} plfold/*_openen \\
        > access_sites.tsv 2> access_summary.tsv
    awk -v start_from=${params.access_start_from} -v start_to=${params.access_start_to} \\
        -v genes_out=start_access.tsv -v sites_out=site_vs_start.tsv \\
        -f ${start_awk} contexts.tsv contexts.fa ${tested} access_sites.tsv plfold/*_openen > start_summary.tsv
    """

    stub:
    """
    printf 'id\\tgenotype\\tclass\\tlocus_tag\\tgene\\tregion\\tstart\\tend\\tgc\\tdG\\tpair_start\\tpair_end\\tacc\\tdG_open\\tdG_open_gc\\tdG_open_pair\\tdG_total\\n' > access_sites.tsv
    printf 'genotype\\tregion\\tclass\\tmetric\\tvalue\\n' > access_summary.tsv
    touch contexts.tsv
    printf 'genotype\\tlocus_tag\\tgene\\tgroup\\tuRBS_regions\\tstart_first\\tstart_last\\tgc_start\\tacc_start\\tdG_open_start\\tdG_open_start_gc\\n' > start_access.tsv
    printf 'id\\tgenotype\\tclass\\tlocus_tag\\tregion\\tacc\\tacc_start\\tdelta_acc\\tdG_open_gc\\tdG_open_start_gc\\tdelta_dG_open_gc\\n' > site_vs_start.tsv
    printf 'genotype\\ttest\\tgroup\\treference\\tmetric\\tvalue\\n' > start_summary.tsv
    """
}
