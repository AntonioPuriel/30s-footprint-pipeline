// Step 18: de novo motif discovery with STREME (MEME Suite) in the sites of
// step 15, against the matched background windows of step 16 (same length and
// region), against the same background also matched for G+C, and against
// shuffled copies of the sites (dinucleotides kept).
process MOTIFS {
    label 'process_low'
    publishDir "${params.outdir}/11_motifs", mode: 'copy', pattern: '{motif_sets.tsv,motif_summary.tsv,streme}'
    conda 'bioconda::meme=5.5.9'

    input:
    path windows      // usd_sites.tsv (step 16: sites and background windows)
    path sets_awk     // bin/motif_sets.awk
    path summary_awk  // bin/motif_summary.awk

    output:
    path "motif_sets.tsv",    emit: sets
    path "motif_summary.tsv", emit: summary
    path "streme",            emit: streme, optional: true
    tuple val("${task.process}"), val('streme'), eval("streme --version 2> /dev/null || true"), topic: versions

    script:
    """
    set -o pipefail
    awk -v min_seqs=${params.motif_min_seqs} -v matched=${params.motif_matched} -v seed=${params.motif_seed} \\
        -f ${sets_awk} ${windows} > motif_sets.tsv
    mkdir streme
    opts="--rna --minw ${params.motif_minw} --maxw ${params.motif_maxw} --nmotifs ${params.motif_nmotifs} --seed ${params.motif_seed} --verbosity 1"
    for set in \$(awk -F'\\t' 'NR > 1 && \$NF == "yes" { print \$1 "." \$2 }' motif_sets.tsv); do
        streme --p \$set.primary.fa --n \$set.control.fa    \$opts --oc streme/\$set.background
        streme --p \$set.primary.fa --n \$set.control_gc.fa \$opts --oc streme/\$set.background_gc
        streme --p \$set.primary.fa --order 1               \$opts --oc streme/\$set.shuffled
    done
    # streme.txt and streme.html are kept; sites.tsv, sequences.tsv and the xml are not needed
    find streme -type f ! -name streme.txt ! -name streme.html -delete
    awk -v evalue=${params.motif_evalue} -f ${summary_awk} \$(ls streme/*/streme.txt 2> /dev/null) /dev/null > motif_summary.tsv
    """

    stub:
    """
    printf 'genotype\\tset\\tsites\\tbackground\\tbackground_gc\\tgc_sites\\tgc_background\\tgc_background_gc\\trun\\n' > motif_sets.tsv
    printf 'genotype\\tset\\tcontrol\\trank\\tconsensus\\twidth\\tsites\\tevalue\\tsignificant\\tsd_like\\tau\\tau_rich\\n' > motif_summary.tsv
    mkdir streme
    """
}
