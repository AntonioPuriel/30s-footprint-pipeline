// Step 20: ranked candidate list. Every uRBS of step 15 with the evidence of
// steps 15-19 side by side (site strength and FDR, SD-like motif and pairing
// with the anti-SD, accessibility, conservation of the uSD, the reference
// sites in the other genotypes), ranked within each genotype and region.
process PRIORITISE {
    label 'process_low'
    publishDir "${params.outdir}/13_candidates", mode: 'copy'

    input:
    path sites          // urbs_sites.tsv (step 15)
    path usd            // usd_sites.tsv, seed 1 (step 16)
    path access         // access_sites.tsv, seed 1 (step 17)
    path start          // start_access.tsv, seed 1 (step 17b)
    path comparison     // site_comparison.tsv (step 15b), or an empty file
    path conservation   // conservation_motifs.tsv (step 19), or an empty file
    path prioritise_awk // bin/prioritise.awk

    output:
    path "candidates.tsv", emit: candidates

    script:
    """
    awk -v reference=${params.urbs_reference} -f ${prioritise_awk} \\
        ${sites} ${usd} ${access} ${start} ${comparison} ${conservation} > candidates.tsv
    """

    stub:
    """
    printf 'genotype\\tregion\\trank\\tlocus_tag\\tgene\\tscore\\n' > candidates.tsv
    """
}
