// Step 16: pairing of the uRBS with the anti-Shine-Dalgarno (3' end of the
// 16S rRNA), with ViennaRNA RNAduplex, against background windows matched in
// length and region and against shuffled copies of each window (composition).
process USD_PAIRING {
    label 'process_low'
    tag "seed ${seed}"
    // seed 1: the results (09_usd); other seeds: only the summary (seeds/seed_<n>)
    publishDir "${params.outdir}", mode: 'copy', saveAs: { fn ->
        seed == 1 ? "09_usd/${fn}" : (fn == 'usd_summary.tsv' ? "seeds/seed_${seed}/${fn}" : null)
    }
    conda 'bioconda::viennarna=2.7.0'

    input:
    val seed         // random draws of the background windows and shuffles
    path fasta       // genome
    path genes       // gene_tss.tsv (step 15)
    path sites       // urbs_sites.tsv (step 15, all genotypes)
    path windows_awk // bin/usd_windows.awk
    path shuffle_awk // bin/usd_shuffle.awk
    path summary_awk // bin/usd_summary.awk

    output:
    tuple val(seed), path("usd_sites.tsv"),   emit: sites
    tuple val(seed), path("usd_summary.tsv"), emit: summary
    path "usd_windows_report.tsv", emit: report
    tuple val("${task.process}"), val('viennarna'), eval("RNAduplex --version | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    set -o pipefail
    awk -v background=${params.usd_background} -v seed=${seed} \\
        -f ${windows_awk} ${fasta} ${genes} ${sites} > windows.tsv 2> usd_windows_report.tsv
    awk -v probe=${params.usd_anti_sd} '{ print ">" \$1; print \$9; print probe }' windows.tsv \\
        | RNAduplex > duplex.txt
    awk -v shuffles=${params.usd_shuffles} -v probe=${params.usd_anti_sd} -v seed=${seed} \\
        -f ${shuffle_awk} windows.tsv \\
        | RNAduplex > shuffled.txt
    awk -v strong=${params.usd_strong} -f ${summary_awk} windows.tsv duplex.txt shuffled.txt \\
        > usd_sites.tsv 2> usd_summary.tsv
    """

    stub:
    """
    printf 'id\\tgenotype\\tclass\\tlocus_tag\\tgene\\tregion\\tstart\\tend\\tsequence\\tdG\\tpair_start\\tpair_end\\tdG_shuffled\\tdG_excess\\n' > usd_sites.tsv
    printf 'genotype\\tregion\\tclass\\tmetric\\tvalue\\n' > usd_summary.tsv
    touch usd_windows_report.tsv
    """
}
