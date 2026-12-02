// Step 18: de novo motif discovery with STREME (MEME Suite) in the sites of
// step 15, against the matched background windows of step 16 (same length and
// region), against the same background also matched for G+C, and against
// shuffled copies of the sites (dinucleotides kept).
process MOTIFS {
    label 'process_low'
    tag "seed ${seed}"
    // seed 1: the results (11_motifs); other seeds: only the summary (seeds/seed_<n>)
    publishDir "${params.outdir}", mode: 'copy', saveAs: { fn ->
        seed == 1 ? "11_motifs/${fn}" : (fn == 'motif_summary.tsv' ? "seeds/seed_${seed}/${fn}" : null)
    }
    conda 'bioconda::meme=5.5.9'

    input:
    tuple val(seed), path(windows)  // usd_sites.tsv of one seed (step 16: sites and background windows); the seed also drives the G+C-matched sets and STREME
    path sets_awk     // bin/motif_sets.awk
    path summary_awk  // bin/motif_summary.awk

    output:
    path "motif_sets.tsv",    emit: sets
    tuple val(seed), path("motif_summary.tsv"), emit: summary
    path "streme",            emit: streme, optional: true
    tuple val("${task.process}"), val('streme'), eval("streme --version 2> /dev/null || true"), topic: versions

    script:
    """
    set -o pipefail
    awk -v min_seqs=${params.motif_min_seqs} -v matched=${params.motif_matched} -v seed=${seed} \\
        -f ${sets_awk} ${windows} > motif_sets.tsv
    mkdir streme
    opts="--rna --minw ${params.motif_minw} --maxw ${params.motif_maxw} --nmotifs ${params.motif_nmotifs} --seed ${seed} --verbosity 1"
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
