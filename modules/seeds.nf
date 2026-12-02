// Steps 16-18 run once per seed (--seeds): every random draw (background
// windows, shuffles, G+C-matched sets, STREME hold-out) changes with the seed.
// This step summarises every metric over the seeds: the results of seed 1 and
// how much they move with the draw.
process SEED_SUMMARY {
    label 'process_low'
    publishDir "${params.outdir}/reports", mode: 'copy'

    input:
    path usd          // usd_summary.tsv of every seed, seed in the first column
    path access       // access_summary.tsv of every seed
    path start        // start_summary.tsv of every seed
    path motifs       // motif_summary.tsv of every seed
    path summary_awk  // bin/seed_summary.awk

    output:
    path "seed_summary.tsv",        emit: summary
    path "motif_seed_summary.tsv",  emit: motifs

    script:
    """
    awk -v alpha=${params.seed_alpha} -v motifs_out=motif_seed_summary.tsv -f ${summary_awk} \\
        ${usd} ${access} ${start} ${motifs} > seed_summary.tsv
    """

    stub:
    """
    printf 'source\\tkey\\tmetric\\tseeds\\tseed_1\\tmedian\\tmin\\tmax\\tseeds_p_le_0.05\\n' > seed_summary.tsv
    printf 'genotype\\tset\\tcontrol\\tseeds\\tseeds_significant\\tseeds_sd_like\\tseeds_au_rich\\tseed_1_significant\\tmost_frequent\\tmost_frequent_seeds\\n' > motif_seed_summary.tsv
    """
}
