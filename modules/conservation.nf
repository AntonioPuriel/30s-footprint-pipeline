// Step 19: conservation of the uSD position in orthologous 5' regions.
// Orthologs of the query genes in each genome of the panel
// (assets/conservation_panel.tsv), as reciprocal best hits of DIAMOND blastp,
// with the sequence upstream of their start codon.
process ORTHOLOGS {
    label 'process_medium'
    tag "${accession}"
    conda 'bioconda::diamond=2.1.11'

    input:
    tuple val(accession), path(fna, stageAs: 'subject.fna'), path(gff, stageAs: 'subject.gff'), path(faa, stageAs: 'subject.faa')
    tuple path(query_gff, stageAs: 'query.gff'), path(query_faa, stageAs: 'query.faa')
    path upstream_awk  // bin/ortholog_upstream.awk

    output:
    path "${accession}.orthologs.tsv",        emit: orthologs
    path "${accession}.ortholog_metrics.tsv", emit: metrics
    tuple val("${task.process}"), val('diamond'), eval("diamond version 2> /dev/null | sed 's/^diamond version //'"), topic: versions

    script:
    """
    set -o pipefail
    diamond makedb --in ${query_faa} -d query --quiet
    diamond makedb --in ${faa} -d subject --quiet
    opts="--more-sensitive --evalue ${params.conservation_evalue} --max-target-seqs 5 --threads ${task.cpus} --quiet \\
          --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore"
    diamond blastp -q ${query_faa} -d subject \$opts -o forward.tsv
    diamond blastp -q ${faa} -d query \$opts -o reverse.tsv
    awk -v accession=${accession} -v upstream=${params.conservation_upstream} -v min_cover=${params.conservation_min_cover} \\
        -f ${upstream_awk} ${query_gff} ${gff} forward.tsv reverse.tsv ${fna} \\
        > ${accession}.orthologs.tsv 2> ${accession}.ortholog_metrics.tsv
    """

    stub:
    """
    touch ${accession}.orthologs.tsv
    printf '${accession}\\torthologs\\t0\\n' > ${accession}.ortholog_metrics.tsv
    """
}

// Is the SD-like motif of each FarUTR uRBS (uSD) kept at a similar distance from
// the start codon in the orthologs, more than the other SD-like motifs of the
// same 5'UTRs?
process CONSERVATION {
    label 'process_low'
    publishDir "${params.outdir}/12_conservation", mode: 'copy'

    input:
    path fasta
    path genes         // gene_tss.tsv (step 15)
    path tested        // tested_genes.tsv (step 15)
    path sites         // urbs_sites.tsv (step 15)
    path panel         // assets/conservation_panel.tsv
    path orthologs     // orthologs.tsv: every genome of the panel
    path summary_awk   // bin/sd_conservation.awk

    output:
    path "conservation_summary.tsv", emit: summary
    path "conservation_motifs.tsv",  emit: motifs

    script:
    """
    awk -v tol=${params.conservation_tol} -v thresholds=${params.conservation_thresholds} \\
        -v upstream=${params.conservation_upstream} -v motifs_out=conservation_motifs.tsv \\
        -f ${summary_awk} ${fasta} ${genes} ${tested} ${sites} ${panel} ${orthologs} > conservation_summary.tsv
    """

    stub:
    """
    printf 'genotype\\tthreshold\\tgroup\\tspecies\\tmetric\\tvalue\\n' > conservation_summary.tsv
    printf 'genotype\\tthreshold\\tgroup\\tlocus_tag\\tgene\\tmotif\\tscore\\tend\\tspecies\\trole\\tortholog\\tconserved\\texpected\\n' > conservation_motifs.tsv
    """
}
