// Step 17: accessibility of the sites and of their anti-SD pairing, with
// ViennaRNA RNAplfold (local folding of each mRNA 5' region), against the
// background windows of step 16 and with a composition control.
process ACCESSIBILITY {
    label 'process_low'
    publishDir "${params.outdir}/10_access", mode: 'copy', pattern: '{access_sites,access_summary,contexts}.tsv'
    conda 'bioconda::viennarna=2.7.0'

    input:
    path fasta        // genome
    path genes        // gene_tss.tsv (step 15)
    path windows      // usd_sites.tsv (step 16: sites, background windows, anti-SD duplexes)
    path context_awk  // bin/access_context.awk
    path summary_awk  // bin/access_summary.awk

    output:
    path "access_sites.tsv",   emit: sites
    path "access_summary.tsv", emit: summary
    path "contexts.tsv",       emit: contexts
    tuple val("${task.process}"), val('viennarna'), eval("RNAplfold --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    set -o pipefail
    awk -v flank=${params.access_flank} -v table=contexts.tsv \\
        -f ${context_awk} ${fasta} ${genes} ${windows} > contexts.fa
    # -u: the longest window; RNAplfold writes <locus_tag>_openen and _dp.ps per sequence
    span=\$(awk -F'\\t' 'NR > 1 && \$8 - \$7 + 1 > m { m = \$8 - \$7 + 1 } END { print m + 0 }' ${windows})
    mkdir plfold
    (cd plfold && RNAplfold -W ${params.access_window} -L ${params.access_span} -u \$span -O < ../contexts.fa)
    rm -f plfold/*_dp.ps
    awk -f ${summary_awk} contexts.tsv ${windows} plfold/*_openen \\
        > access_sites.tsv 2> access_summary.tsv
    """

    stub:
    """
    printf 'id\\tgenotype\\tclass\\tlocus_tag\\tgene\\tregion\\tstart\\tend\\tgc\\tdG\\tpair_start\\tpair_end\\tacc\\tdG_open\\tdG_open_gc\\tdG_open_pair\\tdG_total\\n' > access_sites.tsv
    printf 'genotype\\tregion\\tclass\\tmetric\\tvalue\\n' > access_summary.tsv
    touch contexts.tsv
    """
}
