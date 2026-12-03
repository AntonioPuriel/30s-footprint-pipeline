#!/usr/bin/env nextflow
/*
 * 30s-footprint-pipeline: 30S and 70S ribosome footprints in bacteria
 * Steps 7-15 of the workflow: trimming, ncRNA removal, alignment, footprint QC,
 * pileups, tracks, reads around start codons and upstream 30S binding sites
 * (uRBS). Steps 16-20 (anti-SD, accessibility, motifs, prioritisation) come next.
 * Author: Antonio Puriel Hernández
 */

include { PREPARE_REFERENCE                       } from './modules/prepare_reference'
include { BOWTIE2_BUILD as BUILD_CONTAMINANTS     } from './modules/bowtie2_build'
include { BOWTIE2_BUILD as BUILD_GENOME           } from './modules/bowtie2_build'
include { CUTADAPT                                } from './modules/cutadapt'
include { REMOVE_RRNA                             } from './modules/remove_rrna'
include { ALIGN                                   } from './modules/align'
include { FOOTPRINT_LENGTHS; LENGTH_SUMMARY       } from './modules/footprint_lengths'
include { PILEUP                                  } from './modules/pileup'
include { BIGWIG                                  } from './modules/bigwig'
include { START_WINDOWS; READ_TABLE               } from './modules/start_windows'
include { ASSIGN_TSS; CALL_URBS; RAREFY_URBS; COMPARE_SITES } from './modules/urbs'
include { USD_PAIRING                             } from './modules/usd'
include { ACCESSIBILITY                           } from './modules/access'
include { MOTIFS                                  } from './modules/motifs'
include { SEED_SUMMARY                            } from './modules/seeds'
include { ORTHOLOGS; CONSERVATION                 } from './modules/conservation'
include { PRIORITISE                              } from './modules/prioritise'

workflow {

    // ---- Parameter checks ----
    if (!params.input) {
        error "Please provide a samplesheet with --input (columns: sample,fastq,subunit,genotype)"
    }
    if (!params.genome_fasta || !params.genome_gff) {
        error "Please provide the reference genome with --genome_fasta and its annotation with --genome_gff"
    }
    if (!params.adapter && !workflow.stubRun) {
        error "Please provide the 3' adapter with --adapter. Read it from the reads first: slurm/run_all.sh writes data/read_inspection.txt"
    }
    if (params.utr_max > params.window_upstream) {
        error "--utr_max (${params.utr_max}) cannot be larger than --window_upstream (${params.window_upstream}): step 15 only sees the reads of the step 14 windows"
    }
    def n_seeds = params.seeds.toString().isInteger() ? params.seeds.toString().toInteger() : 0
    if (n_seeds < 1) {
        error "--seeds must be a whole number, at least 1 (got '${params.seeds}')"
    }
    if (params.conservation_dir && params.conservation_upstream < params.utr_max + params.conservation_tol) {
        error "--conservation_upstream (${params.conservation_upstream}) must be at least --utr_max + --conservation_tol (${params.utr_max + params.conservation_tol})"
    }
    if (params.umi) {
        error "--umi: UMI extraction and deduplication (step 10) are not written yet. Without UMIs, do not deduplicate by position alone"
    }

    // ---- Samplesheet: sample,fastq,subunit,genotype ----
    reads = channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!(row.subunit in ['30S', '70S'])) {
                error "Sample '${row.sample}': subunit must be 30S or 70S (got '${row.subunit}')"
            }
            def meta = [id: row.sample, subunit: row.subunit, genotype: row.genotype ?: 'NA']
            tuple(meta, file(row.fastq, checkIfExists: true))
        }

    // ---- Reference ----
    fasta = file(params.genome_fasta, checkIfExists: true)
    gff   = file(params.genome_gff, checkIfExists: true)
    PREPARE_REFERENCE(fasta, gff, file("${projectDir}/bin/contaminants.awk", checkIfExists: true))
    BUILD_CONTAMINANTS(PREPARE_REFERENCE.out.contaminants.map { fa -> tuple('contaminants', fa) })
    BUILD_GENOME(channel.value(tuple('genome', fasta)))

    // ---- Step 7: trimming ----
    CUTADAPT(reads)

    // ---- Step 8: ncRNA removal ----
    // (the indexes are value channels: one index for every sample)
    REMOVE_RRNA(CUTADAPT.out.reads, BUILD_CONTAMINANTS.out.index, PREPARE_REFERENCE.out.table,
                file("${projectDir}/bin/ncrna_counts.awk", checkIfExists: true))
    REMOVE_RRNA.out.counts
        .collectFile(name: 'ncrna_counts.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                     storeDir: "${params.outdir}/02_rrna")

    // ---- Step 9: alignment ----
    ALIGN(REMOVE_RRNA.out.reads, BUILD_GENOME.out.index)

    // ---- Step 10: deduplication: skipped without UMIs (see the checks above) ----

    // ---- Step 11: footprint lengths ----
    FOOTPRINT_LENGTHS(ALIGN.out.bam)
    lengths = FOOTPRINT_LENGTHS.out.tsv
        .collectFile(name: 'footprint_lengths.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                     storeDir: "${params.outdir}/04_footprint_qc")
    LENGTH_SUMMARY(lengths)

    // ---- Steps 12-13: pileups and tracks ----
    PILEUP(ALIGN.out.bam)
    BIGWIG(PILEUP.out.bedgraph, PREPARE_REFERENCE.out.sizes)

    // ---- Step 14: reads around the annotated start codons ----
    START_WINDOWS(PREPARE_REFERENCE.out.sizes, gff, file("${projectDir}/bin/start_windows.awk", checkIfExists: true))
    READ_TABLE(ALIGN.out.bam, START_WINDOWS.out.bed, file("${projectDir}/bin/read_table.awk", checkIfExists: true))
    def windows_dir = "${params.outdir}/07_start_windows"
    READ_TABLE.out.regions
        .collectFile(name: 'gene_regions.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: windows_dir)
    READ_TABLE.out.metagene_5p
        .collectFile(name: 'metagene_5p.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: windows_dir)
    READ_TABLE.out.metagene_3p
        .collectFile(name: 'metagene_3p.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: windows_dir)
    READ_TABLE.out.ends_2d
        .collectFile(name: 'ends_2d.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: windows_dir)
    READ_TABLE.out.metrics
        .collectFile(name: 'start_windows_summary.tsv', storeDir: "${params.outdir}/reports",
                     sort: { f -> f.name }, seed: "sample\tmetric\treads\n")

    // ---- Step 15: upstream 30S binding sites (uRBS), one call per genotype ----
    // Needs the transcription start sites (--tss_gff) and, per genotype, a 30S
    // and a 70S library. Library size: reads aligned with MAPQ >= --min_mapq.
    if (params.tss_gff) {
        ASSIGN_TSS(file(params.tss_gff, checkIfExists: true), gff, START_WINDOWS.out.bed,
                   file("${projectDir}/bin/assign_tss.awk", checkIfExists: true))
        aligned = ALIGN.out.metrics.map { f ->
            def fields = f.text.trim().split('\t')
            tuple(fields[0], fields[2] as long)
        }
        pairs = READ_TABLE.out.reads
            .map { meta, table -> tuple(meta.id, meta, table) }
            .join(aligned)
            .map { _id, meta, table, n -> tuple(meta.genotype, meta.subunit, table, n) }
            .groupTuple()
            .filter { genotype, subunits, _tables, _n ->
                def ok = subunits.sort(false) == ['30S', '70S']
                if (!ok) {
                    log.warn "Step 15 skips genotype ${genotype}: it needs one 30S and one 70S library (has ${subunits})"
                }
                return ok
            }
            .map { genotype, subunits, tables, n ->
                def i30 = subunits.indexOf('30S')
                def i70 = subunits.indexOf('70S')
                tuple(genotype, tables[i30], n[i30], tables[i70], n[i70])
            }
        CALL_URBS(pairs, ASSIGN_TSS.out.genes, file("${projectDir}/bin/call_urbs.awk", checkIfExists: true))
        // Collected files are sorted by file name, not by path: the path holds the
        // task hash, and the order of the rows sets which random background and
        // shuffles each site gets in steps 16-18.
        urbs_sites = CALL_URBS.out.sites
            .collectFile(name: 'urbs_sites.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                         storeDir: "${params.outdir}/08_urbs")

        // ---- Steps 16-18 run once per seed: seed 1 gives the results ----
        seeds = channel.of(1..n_seeds)

        // ---- Step 16: pairing of the sites with the anti-SD ----
        USD_PAIRING(seeds, fasta, ASSIGN_TSS.out.genes, urbs_sites.first(),
                    file("${projectDir}/bin/usd_windows.awk", checkIfExists: true),
                    file("${projectDir}/bin/usd_shuffle.awk", checkIfExists: true),
                    file("${projectDir}/bin/usd_summary.awk", checkIfExists: true))

        // ---- Step 17: accessibility of the sites and of their anti-SD pairing ----
        // ---- 17b: the start region of every tested gene ----
        tested_genes = CALL_URBS.out.tested
            .collectFile(name: 'tested_genes.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                         storeDir: "${params.outdir}/08_urbs")
        ACCESSIBILITY(fasta, ASSIGN_TSS.out.genes, USD_PAIRING.out.sites, tested_genes.first(),
                      file("${projectDir}/bin/access_context.awk", checkIfExists: true),
                      file("${projectDir}/bin/access_summary.awk", checkIfExists: true),
                      file("${projectDir}/bin/access_start.awk", checkIfExists: true))

        // ---- Step 18: de novo motifs in the sites ----
        MOTIFS(USD_PAIRING.out.sites,
               file("${projectDir}/bin/motif_sets.awk", checkIfExists: true),
               file("${projectDir}/bin/motif_summary.awk", checkIfExists: true))

        // ---- Robustness of steps 16-18 to the random draws ----
        // Each summary of every seed, with the seed in the first column
        def with_seed = { name, ch ->
            ch.collectFile(name: name, sort: true, seed: "# seed, then the columns of ${name}\n") { seed, f ->
                f.readLines().drop(1).findAll { line -> line }.collect { line -> "${seed}\t${line}\n" }.join('')
            }
        }
        SEED_SUMMARY(
            with_seed.call('usd_summary.tsv', USD_PAIRING.out.summary),
            with_seed.call('access_summary.tsv', ACCESSIBILITY.out.summary),
            with_seed.call('start_summary.tsv', ACCESSIBILITY.out.start_summary),
            with_seed.call('motif_summary.tsv', MOTIFS.out.summary),
            file("${projectDir}/bin/seed_summary.awk", checkIfExists: true))

        // ---- Step 19: conservation of the uSD position in orthologous 5' regions ----
        if (params.conservation_dir) {
            def cdir  = file(params.conservation_dir, checkIfExists: true)
            def panel = file(params.conservation_panel, checkIfExists: true)
            def rows  = panel.readLines().drop(1).findAll { line -> line.trim() }.collect { line -> line.split('\t') }
            def query = rows.findAll { row -> row[3] == 'query' }
            if (query.size() != 1) {
                error "${params.conservation_panel}: exactly one genome must have role 'query' (found ${query.size()})"
            }
            def genome_files = { acc ->
                ['genomic.fna', 'genomic.gff', 'protein.faa'].collect { name -> file("${cdir}/${acc}/${name}", checkIfExists: true) }
            }
            def q = genome_files.call(query[0][0])
            subjects = channel.fromList(rows.findAll { row -> row[3] != 'query' }.collect { row ->
                def f = genome_files.call(row[0])
                tuple(row[0], f[0], f[1], f[2])
            })
            ORTHOLOGS(subjects, channel.value(tuple(q[1], q[2])),
                      file("${projectDir}/bin/ortholog_upstream.awk", checkIfExists: true))
            orthologs = ORTHOLOGS.out.orthologs
                .collectFile(name: 'orthologs.tsv', sort: { f -> f.name }, storeDir: "${params.outdir}/12_conservation")
            ORTHOLOGS.out.metrics
                .collectFile(name: 'ortholog_metrics.tsv', sort: { f -> f.name }, storeDir: "${params.outdir}/12_conservation",
                             seed: "species\tmetric\tvalue\n")
            CONSERVATION(fasta, ASSIGN_TSS.out.genes, tested_genes.first(), urbs_sites.first(), panel, orthologs,
                         file("${projectDir}/bin/sd_conservation.awk", checkIfExists: true))
            conservation_motifs = CONSERVATION.out.motifs
        }
        else {
            log.warn "Step 19 (conservation) skipped: download the genomes of the panel (slurm/fetch_conservation.sh) and give --conservation_dir"
            conservation_motifs = channel.of(file("${projectDir}/assets/empty.tsv", checkIfExists: true))
        }

        CALL_URBS.out.metrics
            .collectFile(name: 'urbs_summary.tsv', storeDir: "${params.outdir}/reports",
                         sort: { f -> f.name }, seed: "genotype\tmetric\tvalue\n")

        // ---- Genotype comparison: every genotype against --urbs_reference ----
        // Rarefaction (number of uRBS at matched depth) and the reference
        // uRBS_fdr sites counted in each genotype (strength).
        reference = pairs.filter { genotype, _t30, _n30, _t70, _n70 -> genotype == params.urbs_reference }
        others    = pairs.filter { genotype, _t30, _n30, _t70, _n70 -> genotype != params.urbs_reference }
        RAREFY_URBS(
            others
                .map { genotype, _t30, n30, _t70, n70 -> tuple(genotype, n30, n70) }
                .combine(reference),
            ASSIGN_TSS.out.genes,
            file("${projectDir}/bin/downsample.awk", checkIfExists: true),
            file("${projectDir}/bin/call_urbs.awk", checkIfExists: true))
        RAREFY_URBS.out.table
            .collectFile(name: 'rarefaction.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                         storeDir: "${params.outdir}/08_urbs/genotypes")
        ref_sites = CALL_URBS.out.sites
            .filter { f -> f.name == "${params.urbs_reference}.urbs_sites.tsv" }
            .first()
        COMPARE_SITES(
            others
                .map { genotype, t30, _n30, _t70, _n70 -> tuple(genotype, t30) }
                .combine(reference.map { genotype, t30, _n30, _t70, _n70 -> tuple(genotype, t30) }),
            ref_sites,
            file("${projectDir}/bin/compare_sites.awk", checkIfExists: true))
        site_comparison = COMPARE_SITES.out.sites
            .collectFile(name: 'site_comparison.tsv', keepHeader: true, skip: 1, sort: { f -> f.name },
                         storeDir: "${params.outdir}/08_urbs/genotypes")
        COMPARE_SITES.out.metrics
            .collectFile(name: 'genotype_comparison.tsv', storeDir: "${params.outdir}/reports",
                         sort: { f -> f.name }, seed: "genotype\tmetric\tvalue\n")

        // ---- Step 20: ranked candidate list (seed 1 for steps 16-17) ----
        def seed_one = { ch -> ch.filter { seed, _f -> seed == 1 }.map { _seed, f -> f }.first() }
        PRIORITISE(
            urbs_sites.first(),
            seed_one.call(USD_PAIRING.out.sites),
            seed_one.call(ACCESSIBILITY.out.sites),
            seed_one.call(ACCESSIBILITY.out.start),
            site_comparison.ifEmpty(file("${projectDir}/assets/empty.tsv", checkIfExists: true)).first(),
            conservation_motifs.first(),
            file("${projectDir}/bin/prioritise.awk", checkIfExists: true))
    }
    else {
        log.warn "Step 15 (uRBS) skipped: give the transcription start sites with --tss_gff (RegulonDB PromoterSet.gff3)"
    }

    // ---- Reads kept at each step, one line per sample and step ----
    CUTADAPT.out.metrics
        .mix(REMOVE_RRNA.out.metrics, ALIGN.out.metrics)
        .collectFile(name: 'read_summary.tsv', storeDir: "${params.outdir}/reports",
                     sort: { f -> f.name }, seed: "sample\tstep\treads\n")

    // ---- Tool versions, one line per process and tool ----
    channel.topic('versions')
        .map { proc, tool, version ->
            def v = version.toString().trim()
            "${proc}\t${tool}\t${v ?: 'unknown'}".toString()
        }
        .unique()
        .collectFile(name: 'software_versions.tsv', storeDir: "${params.outdir}/pipeline_info",
                     newLine: true, sort: true)

    // ---- run_info.txt: what produced the results; optional email ----
    workflow.onComplete = {
        def fileInfo = { label, path ->
            if (!path) {
                return "  ${label.padRight(12)}: not given"
            }
            def f = new File(path.toString())
            def stamp = f.exists() ? new Date(f.lastModified()).format('yyyy-MM-dd') : 'unknown'
            return "  ${label.padRight(12)}: ${path} (last modified ${stamp})"
        }
        def lines = [
            "30s-footprint-pipeline run information",
            "",
            "pipeline         : ${workflow.manifest.name} ${workflow.manifest.version}",
            "commit           : ${workflow.commitId ?: 'local copy'}",
            "nextflow         : ${nextflow.version}",
            "started          : ${workflow.start}",
            "completed        : ${workflow.complete}",
            "duration         : ${workflow.duration}",
            "success          : ${workflow.success}",
            "profile          : ${workflow.profile}",
            "work directory   : ${workflow.workDir}",
            "",
            "command line:",
            "  ${workflow.commandLine}",
            "",
            "reference:",
            fileInfo.call('genome', params.genome_fasta),
            fileInfo.call('annotation', params.genome_gff),
            "",
            "tool versions: pipeline_info/software_versions.tsv",
            "",
            "parameters:"
        ]
        params.sort { entry -> entry.key }.each { key, value ->
            lines << "  ${key.padRight(16)}= ${value}"
        }
        def out = new File("${params.outdir}/run_info.txt")
        out.parentFile?.mkdirs()
        out.text = lines.join('\n') + '\n'

        if (params.email) {
            def status = workflow.success ? 'OK' : 'FAILED'
            def body = ["Status : ${status}", "Error  : ${workflow.errorMessage ?: '-'}", ""] + lines
            try {
                def proc = ['mail', '-s', "30s-footprint-pipeline ${status}: ${workflow.runName}".toString(), params.email.toString()].execute()
                proc.withWriter { w -> w << body.collect { line -> line.toString() }.join('\n') << '\n' }
                proc.waitFor()
            }
            catch (Exception e) {
                System.err.println "30s-footprint-pipeline: could not send the email: ${e.message}"
            }
        }
    }
}
