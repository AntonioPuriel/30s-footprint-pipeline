# 30s-footprint-pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24780690.svg)](https://doi.org/10.5281/zenodo.24780690)

Nextflow DSL2 pipeline for bacterial translation complex profiling: from raw reads of 30S- and 70S-protected mRNA footprints to candidate upstream 30S binding sites (uRBS). Built and run on public data (*E. coli* K-12 MG1655).

> **Status (03/12/2026): version 1.0.0.** Steps 7–20 and the final report are written, tested by stub runs in CI and run end to end on Pyrene with the 6 samples (steps 16–18 over 10 seeds, run 688932). The values below are from those runs. Per-site and per-genotype results are exploratory: there is one library per genotype, without biological replicates.

**Report of the Pyrene run (run 688932, 6 samples, 10 seeds; the code released as v1.0.0, run before the version number was set, so the report reads 0.1.0dev):** [open in the browser](https://antoniopuriel.github.io/30s-footprint-pipeline/report/) ([français](https://antoniopuriel.github.io/30s-footprint-pipeline/report/?lang=fr)). It is the HTML that `report/report.py` writes, copied to `docs/report/index.html`.

## Workflow

Solid boxes are implemented; dashed boxes are planned. Step numbers follow the workflow design (steps 1–6 are wet lab).

```mermaid
flowchart TD
    classDef done fill:#d8ecd8,stroke:#2e7d32,color:#1b3d1b
    classDef planned fill:#f4f4f4,stroke:#888,stroke-dasharray: 5 4,color:#444
    classDef gate fill:#fff3cd,stroke:#b8860b,color:#5a4500
    classDef data fill:#e3ecf7,stroke:#3b6aa0,color:#1d3557

    subgraph PRE["slurm/run_all.sh: one launch on Pyrene"]
        direction TB
        P0["Disk quota and<br/>environment checks"]
        P1[("6 FASTQ from ENA<br/>md5 checked")]
        P2[("RefSeq GCF_000005845.2<br/>genome + GFF, md5 checked")]
        P3["Read inspection<br/>adapters, lengths, 5' bases"]
        G1{"Adapter set in<br/>run_params.yaml?"}
        P0 --> P1 --> P3
        P0 --> P2
        P3 --> G1
    end

    G1 -- "no: stop and report" --> STOP(["Read data/read_inspection.txt,<br/>fill in the adapter, relaunch"])

    subgraph PIPE["main.nf"]
        direction TB
        REF["Reference<br/>chrom sizes, ncRNA set, Bowtie2 indexes"]
        S7["7 · Trimming<br/>cutadapt, Q20, ≥ 12 nt"]
        S8["8 · ncRNA removal<br/>Bowtie2 vs rRNA, tRNA, ncRNA"]
        S9["9 · Alignment<br/>Bowtie2 end-to-end, MAPQ ≥ 10"]
        G2{"10 · UMIs?"}
        S10["10 · Deduplication<br/>umi_tools"]
        S11["11 · Footprint QC<br/>length distributions"]
        S12["12 · Pileups<br/>5', 3' and coverage per strand"]
        S13["13 · Tracks<br/>bigWig for IGV"]
        S14["14 · Start windows<br/>per-read 5' and 3' offsets,<br/>regions, metagene tables"]
        S15["15 · uRBS calling<br/>RegulonDB TSS, 30S peaks in the 5′UTR<br/>30S ≥ Start and 30S/70S ≥ 5<br/>FDR from per-gene permutations<br/>15b · WT vs mutants: rarefaction, site strength"]
        S16["16 · uSD / anti-SD<br/>RNAduplex vs matched background<br/>and shuffled copies"]
        S17["17 · Accessibility<br/>RNAplfold opening energies<br/>G+C control, duplex + opening<br/>17b · start region: genes with vs<br/>without uRBS, site vs own start"]
        S18["18 · Motifs<br/>STREME vs matched background,<br/>G+C-matched and shuffled"]
        S19["19 · Conservation<br/>uSD position in orthologous 5′UTRs<br/>(Enterobacteriaceae)"]
        S20["20 · Prioritisation<br/>scored candidate table, WT vs mutants"]

        REF --> S8 & S9
        S7 --> S8 --> S9 --> G2
        G2 -- "no: skip, never by position" --> S11
        G2 -- yes --> S10 --> S11
        S9 --> S12 --> S13
        S12 --> S14 --> S15
        S15 --> S16 & S18 & S19
        S16 --> S17
        S16 & S17 & S18 & S19 --> S20
    end

    G1 -- yes --> S7
    P2 --> REF

    S11 & S13 & S20 --> OUT[["results/<br/>reports, BAM, bigWig, candidates,<br/>run_info.txt, run_all_report.txt"]]

    class P0,P3,REF,S7,S8,S9,S11,S12,S13,S14,S15,S16,S17,S18,S19,S20 done
    class S10 planned
    class G1,G2 gate
    class P1,P2,OUT data
```

## Data

**GSE122870 = BioProject PRJNA506724**: Sharma & Anand, *Nucleic Acids Res* 2019, "Ribosome assembly defects subvert initiation Factor3 mediated scrutiny of bona fide start signal" (PMID 31586395, PMC6868393, doi 10.1093/nar/gkz825).

| Sample | GSM | SRR | Reads |
|---|---|---|---|
| 30S_RPF_Wt | GSM3487541 | SRR8239838 | 12.3 M |
| 30S_RPF_ΔrbfA | GSM3487542 | SRR8239839 | 11.4 M |
| 30S_RPF_ΔksgA | GSM3487543 | SRR8239840 | 10.1 M |
| 70S_RPF_Wt | GSM3487544 | SRR8239841 | 11.6 M |
| 70S_RPF_ΔrbfA | GSM3487545 | SRR8239842 | 15.8 M |
| 70S_RPF_ΔksgA | GSM3487546 | SRR8239843 | 7.3 M |

NextSeq 500, single-end 75 nt, about 1.5 GB of compressed FASTQ. URLs and md5 sums in `assets/runs.tsv`. Metadata from the ENA portal API and NCBI E-utilities (the GEO website blocks automated requests with a reCAPTCHA).

**Reference:** RefSeq GCF_000005845.2 (NC_000913.3) genome and GFF3, the same assembly as the NAR study.

**Excluded:** GSE69782 (PMID 27460773): in vitro selection with randomised libraries (N20U, N8M…), not mappable to the genome.

### Methods of the source study, and how this pipeline follows them

From the NAR methods (TCP-seq adapted to *E. coli*). Cells carry the plasmid pAGG-GFP-8R (arabinose-induced). They are grown in LB at 25 °C to OD600 0.4 and cross-linked with formaldehyde. Lysates are digested with MNase and the 30S and 70S fractions are separated on sucrose gradients. Footprints of 10–80 nt are size-selected, and libraries are made with the TruSeq Small RNA kit (15 PCR cycles).

| Step | NAR 2019 | This pipeline |
|---|---|---|
| 7 Quality | FASTX `fastq_quality_trimmer`, Phred 20 | cutadapt `--quality-cutoff 20` |
| 7 Adapter | `TGGAATTCTCGGGTGCCAAGGAACTC` (cutadapt 1.5) | same adapter, confirmed in the reads by `run_all.sh` before the run |
| 7 Length | footprints of 12–75 nt | `--min_length 12` |
| 8 ncRNA | STAR against `rna_from_genomic.fna` (rRNA, tRNA, sRNA, other ncRNA) | Bowtie2 against the GFF features `rRNA,tRNA,ncRNA,tmRNA,SRP_RNA,RNase_P_RNA`, plus `ssrA` by gene name (`--remove_genes`: RefSeq annotates the tmRNA only as a gene) |
| 9 Alignment | STAR end-to-end, no introns, ≤ 8 % mismatches, unique reads only | Bowtie2 end-to-end `--very-sensitive`, MAPQ ≥ 10. Checked on Pyrene: 12–14 nt reads, shorter than the default seed, align |
| 10 Deduplication | none (no UMIs in TruSeq Small RNA) | none; `--umi` stops the run until UMI handling is written |
| 11 Lengths | 30S: one population at ~14 nt (most mapped 30S footprints 12–20 nt). 70S: ~15, 30 and 40 nt | lengths table and per-sample mode and median |
| 12 Ends | metagene of 5′ and 3′ ends around start codons (P site on the first base of the start codon). The 30S 3′ end (leading edge) stays at the start codon; the 5′ end moves upstream with length | 5′, 3′ and full coverage, per strand |
| Strand | TruSeq Small RNA: the read has the sense of the RNA | strand-specific pileups, as read |

Reads from the plasmid *gfp* mRNA do not map to the genome and are counted as unaligned.

### Limits of the dataset (always state them)

1. **n = 1 per condition.** No biological replicates: no DESeq2, no IDR. The statistics of step 15 come from permutations within each gene and the results are **exploratory**.
2. **No input mRNA.** No normalisation by expression. The uRBS rule uses only the 30S/Start and 30S/70S ratios, which is what the rule of the 30S-seq preprint asks for.
3. **No UMIs** (TruSeq Small RNA). No deduplication; never deduplicate by position alone. PCR duplicates can inflate upstream peaks.
4. **Short 30S footprints** (~14 nt): many map to several places in 4.6 Mb. Uniqueness filtering weighs heavily on the 30S signal.
5. **MNase** cuts preferentially at A/U: footprint ends are imprecise.
6. In the mutants the "30S" fraction includes pre-30S particles.
7. Protocol, kit and read length differ from 30S-seq: **do not compare** counts or footprint lengths with the preprint.

## Question

With a misassembled 30S (ΔrbfA, ΔksgA), do the number, position or strength of 30S binding sites upstream of the start codon (uRBS) change compared with WT? The NAR study looks at start codon recognition; upstream sites are left open.

With n = 1 this is a **hypothesis to generate candidates**, not a result.

## Steps in scope (7–20)

| Step | What | Tool | Note for these data |
|---|---|---|---|
| 7 | Adapter and quality trimming | cutadapt | single-end; adapter from the NAR methods, confirmed in the reads |
| 8 | ncRNA removal | Bowtie2 | % of ncRNA reads recorded per sample; reads counted per feature (tRNA-fMet vs elongator tRNAs, NAR Fig. 5A) |
| 9 | Alignment | Bowtie2 end-to-end, reads ≥ 12 nt | check short reads align |
| 10 | Deduplication | umi_tools | **skipped**: no UMIs |
| 11 | Footprint QC | length distributions, 30S vs 70S | 30S ~14 nt, 70S ~15/30/40 nt |
| 12 | Pileups and ends | 5′, 3′ and full coverage | the full pileup is kept, not only the 3′ end |
| 13 | Tracks | bigWig (+ igv.js session, planned) | — |
| 14 | Windows | reads around annotated start codons (−400 to +100): 5′ and 3′ offsets, regions FarUTR / PreStart / Start / ORF (30S-seq definitions), metagene and 2D tables | regions from the start codon only: the TSS comes in step 15 |
| 15 | uRBS calling | 5′ region from the farthest confirmed RegulonDB TSS (≤ 400 nt), cut at an upstream CDS; peaks of 30S coverage from upstream reads (≥ 10 % of the Start reads), sites of 15–45 nt; uRBS = 30S ≥ Start of the same mRNA **and** 30S/70S ≥ 5 (RPM, pseudocount 1) **and** ≥ 10 30S reads; empirical FDR: each site against 200 permutations of the upstream reads of its own gene (best null site of the UTR), Benjamini-Hochberg; `uRBS_fdr` = uRBS with q ≤ 0.05 under the position null | the preprint rule alone has an FDR of ~0.93 in WT (it measures 30S signal over the whole 5′UTR, not a site); the label null (30S/70S labels shuffled) has almost no power because 70S reads are sparse in 5′UTRs, so it is reported but not used; genes tested need ≥ 10 30S Start reads: far fewer in the shallow mutant libraries; no replicates |
| 15b | Genotype comparison | against `--urbs_reference` (WT). **Number:** the reference subsampled to the depth of each genotype (30S and 70S separately, 10 times) and called again. **Strength:** the reference `uRBS_fdr` sites, with their coordinates, counted in each genotype; site / Start (the rule's measure) and site / rest of the gene's start window (independent of the Start reads); Fisher per site, sign test over the sites with ≥ 10 reads of the other genotype | in the mutants the 30S share on the start codon drops (WT 11.6 %, ΔrbfA 9.3 %, ΔksgA 7.4 % of window reads), which inflates site / Start: compare both measures; no replicates, so per-site p-values are descriptive |
| 16 | uSD / anti-SD | each site of step 15 (classes `uRBS_fdr`, `uRBS`, `site`) paired with the anti-SD (3′ end of the 16S rRNA, `GAUCACCUCCUUA`) with ViennaRNA RNAduplex; against 10 background windows per site of the same length and region from the tested 5′ regions, and against 20 shuffled copies of each window (`dG_excess` = dG − median dG of the copies: the composition control); Mann-Whitney per genotype, region and class | dG follows G+C: the shuffled copies are needed (in WT the FarUTR sites as a whole pair better than background only through composition); mononucleotide shuffles keep the G+C but not the dinucleotide stacks; a single anti-SD sequence |
| 17 | Accessibility | ViennaRNA RNAplfold (`-W 150 -L 100`, the IntaRNA defaults for bacterial mRNA, `-O`): each gene's 5′ region folded from its TSS (at most 150 nt upstream of its first window) to +150 in the ORF; for every window of step 16 (sites and background): `acc`, mean probability that each base is unpaired; `dG_open`, energy to open the whole window; `dG_open_gc`, `dG_open` minus its value expected from G+C and length (least squares on the background windows of the same genotype and region: the composition control); `dG_total`, the anti-SD duplex of step 16 plus the energy to open its paired bases (as in IntaRNA); Mann-Whitney per genotype, region and class | accessibility follows G+C (more G+C, more structure), so `dG_open_gc` is the measure to read; the background is matched in region, not in distance to the TSS, and the 5′ end of an mRNA folds less; for genes cut at an upstream CDS the real mRNA continues upstream of the folded sequence |
| 17b | Start region | the start region (−20 to +14 from the start codon, about what a 30S covers there) of **every** gene tested in step 15, with or without sites (the genes without sites are folded too, from the list `tested_genes.tsv` of step 15): `acc_start`, `dG_open_start` and `dG_open_start_gc` (G+C and length fit over all folded genes). Between genes: genes with a uRBS (rule or FDR, by the region of the uRBS) and genes with sites but no uRBS, against genes without sites, and the uRBS genes against the genes with sites (Mann-Whitney). Within the mRNA: for each FarUTR window, its `acc` and `dG_open_gc` minus those of the start region of its own gene; each class against background (Mann-Whitney) and against 0 (Wilcoxon signed-rank) | the question of the proposal: do uRBS mark mRNAs whose start region is hard to reach? A PreStart uRBS lies inside the start region, so the FarUTR groups are the clean test; few FarUTR uRBS in WT (10 with the FDR, 34 by the rule) |
| 18 | Motifs | STREME 5.5.9 (MEME Suite; RNA alphabet, widths 4–12, 5 motifs per run) per genotype on three sets with ≥ 20 sites: `uRBS_fdr`, all FarUTR sites and all PreStart sites; three controls: the background windows of step 16 (same length and region, no tested site), the same pool matched for G+C (5 windows per site, closest G+C), and shuffled copies of the sites (dinucleotides kept, `--order 1`); `motif_summary.tsv` flags SD-like (AGGA, GGAG, GAGG) and A/U-rich (mean A+U ≥ 0.65) motifs | the G+C matching is partial (the pool is limited to windows of the same length and region); dinucleotide shuffles keep much of the purine-rich SD (AG, GG, GA), so they are a strict control for it; MNase cuts preferentially at A/U, so A/U-rich motifs at the edges of the sites may come from the nuclease; 66 `uRBS_fdr` in WT and 3 in each mutant (the mutants are not tested on that set) |
| 16–18 | Seeds | steps 16–18 run once per seed (`--seeds`, 10 by default): the seed sets the background windows and shuffles of step 16, and with them the backgrounds of step 17, the G+C-matched sets and the STREME hold-out of step 18; seed 1 gives the results in `09_usd/`, `10_access/` and `11_motifs/`; `reports/seed_summary.tsv` gives every summary metric over the seeds (seed 1, median, range and, for p-values, the seeds with p ≤ 0.05) and `reports/motif_seed_summary.tsv` in how many seeds each set and control gives a significant, SD-like or A/U-rich motif | two draws of the same data (runs 686149 and 686170, 03/12/2026) moved the p-values near 0.05: WT FarUTR `uRBS_fdr` dG_excess p = 0.093 and 0.046, PreStart 0.075 and 0.23. Over 10 seeds (run 688932) the FarUTR one holds in 8 (median p = 0.031) and the PreStart one in 3, and the SD motif against the dinucleotide shuffle in 2. A result is read as robust when it holds in most seeds; the README gives seed 1 (the tables) and the number of seeds |
| 19 | Conservation | panel `assets/conservation_panel.tsv`: 11 Enterobacterales ordered by distance to *E. coli* (*Escherichia*; *Citrobacter*, *Salmonella*; *Klebsiella*, *Enterobacter*, *Kluyvera*, *Cronobacter*; *Serratia*, *Yersinia*, *Pectobacterium*) and *Synechocystis* sp. PCC 6803 as a distant contrast, from NCBI Datasets (`slurm/fetch_conservation.sh`). Orthologs: DIAMOND 2.1.11 blastp reciprocal best hits (`--more-sensitive`, E ≤ 10⁻⁵, ≥ 50 % of both proteins covered; identical paralogs left out), with 420 nt upstream of their start codon. SD-like motifs as in B7 (parts of AGGAGGU, 3–7 nt; mild + strong: score ≥ 4; weak too: score ≥ 3), in the groups `uSD` (inside a FarUTR uRBS), `uSD_fdr` (of a `uRBS_fdr`), `site_SD` (any FarUTR site), `other_same` (other FarUTR motifs of the same genes), `other_all` (FarUTR motifs of all tested genes outside the uRBS) and `canonical` (−19 to −3, the positive control). A motif is conserved in a genome when the ortholog has one at least as strong ending within 10 nt of the same distance (FarUTR: not past −20); expected = the share of positions of that ortholog's 5′ region with such a motif within 10 nt (FarUTR: −420 to −20; canonical: the whole 5′ region to −3). Observed / expected and z per genome and pooled over the gradient; Mann-Whitney of the excess per motif, uSD against the other groups | 5′UTRs diverge fast: position, not exact sequence; the ortholog's 5′ region is the genomic sequence upstream of its start (no TSS outside *E. coli*); 11 uSD in WT (score ≥ 4), so only a large difference can be detected; the mutants have 0–3 FarUTR uRBS. RNAalifold, CMfinder and Infernal (structured elements) left for later |
| 20 | Prioritisation | `bin/prioritise.awk`: every uRBS of step 15 (the 30S-seq rule) in one table with the evidence of steps 15–19 side by side: strength (30S/70S, site / Start, 30S reads, `q_position`, `uRBS_fdr`), best SD-like motif in the site (B7 classes), anti-SD duplex dG and `dG_excess` (step 16), `acc`, `dG_open_gc` and `dG_total` (step 17), `dG_open_gc` of the gene's start region (17b), conservation of the uSD over the gradient genomes (step 19: conserved, expected, excess per genome) and, for the reference sites, log2 site / window and its p in each other genotype (15b). Each evidence becomes a percentile among the uRBS of the same genotype and region: strength (mean of 30S/70S and −q), uSD (−`dG_excess`), access (−`dG_total`), conservation (excess; FarUTR only); score = their mean; rank within genotype and region: `uRBS_fdr` first, then score | equal weights, by choice: the table gives every column so that the team can weigh them; percentiles within a small group (3–4 uRBS in each mutant) mean little; seed 1 for steps 16–17; in PreStart the SD-like motif is the canonical SD, so conservation is left out there |

Out of scope: steps 1–6 (wet lab), 21 (wet-lab validation), 22 (interactive viewer, later) and 23 (interpretable model).

## Usage

### On Pyrene (SLURM)

```bash
# once: the environment (command in conf/pyrene.config) and the clone
cd /work/$USER/30s-footprint-pipeline
git clone https://github.com/AntonioPuriel/30s-footprint-pipeline.git repo

# every launch
sbatch --mail-user=<address> repo/slurm/run_all.sh
```

The first launch downloads the data and the reference, writes `data/read_inspection.txt` and stops. Fill in `adapter` in `run_params.yaml` and launch again. The next launches resume (`-resume`) and end with `results/run_all_report.txt`.

### Elsewhere

```bash
nextflow run AntonioPuriel/30s-footprint-pipeline -profile docker \
    --input samplesheet.csv --genome_fasta genome.fna --genome_gff genome.gff \
    --adapter TGGAATTCTCGGGTGCCAAGGAACTC \
    --tss_gff PromoterSet.gff3
```

Step 19 needs the genomes of the panel (`--conservation_dir`, one folder per accession with `genomic.fna`, `genomic.gff` and `protein.faa`); `slurm/fetch_conservation.sh` downloads them from NCBI Datasets (136 MB) and `slurm/run_all.sh` calls it on the first launch. Without `--conservation_dir` step 19 is skipped. The panel's query row must be the reference of the run.

Samplesheet columns: `sample,fastq,subunit,genotype` (subunit: `30S` or `70S`). Step 15 needs a 30S and a 70S library per genotype and the transcription start sites in GFF3: for *E. coli* K-12 MG1655, RegulonDB `https://regulondb.ccg.unam.mx/media/raw/gff3/PromoterSet.gff3` (NC_000913.3 coordinates; `slurm/run_all.sh` downloads it once and records its date and md5). Without `--tss_gff` step 15 is skipped. The `docker` and `singularity` profiles build containers from each process's conda packages with Wave.

### Test

```bash
nextflow run . -profile test -stub-run
```

### Figures

`report/figures.R` draws the figures of `docs/figures_plan.md` from a results folder (R >= 4.1 with ggplot2, data.table and scales; ragg for PNG). It needs only the small tables, not the BAM files:

```bash
Rscript report/figures.R results            # writes results/figures/
# B3 needs the RegulonDB transcription units (operons):
curl -o data/reference/RegulonDB_TUSet.gff3 https://regulondb.ccg.unam.mx/media/raw/gff3/TUSet.gff3
Rscript report/figures.R results results/figures data/reference/RegulonDB_TUSet.gff3
# B8 also needs the genome (data/reference/<reference>.fna, written by slurm/run_all.sh):
Rscript report/figures.R results results/figures data/reference/RegulonDB_TUSet.gff3 data/reference/GCF_000005845.2_ASM584v2.fna
# C7 reads the step 19 panel: assets/conservation_panel.tsv, or a fifth argument
# C4 needs the 30S-seq supplementary table (media-2.xlsx of the preprint) as sixth argument:
Rscript report/figures.R results results/figures data/reference/RegulonDB_TUSet.gff3 data/reference/GCF_000005845.2_ASM584v2.fna assets/conservation_panel.tsv media-2.xlsx
```

Each figure comes as PDF and PNG with its caption in `<id>.caption.txt`. Style: olive, rust and grey on light surfaces, titles in Literata and text in IBM Plex Sans (`report/fonts/`, SIL OFL 1.1, used for the PNG files; the PDF files use them only if they are installed on the system). Written so far: A1 (footprint lengths), A2 (metagene of footprint ends, WT and all samples), A3 (initiator vs elongator tRNA), B1 (where the reads go), B2 (coverage along named genes; needs `07_start_windows/per_sample/`), B3 (mean coverage around the start of first genes of operons; needs the TUSet), B4 (2D map of footprint ends and its projections), B5 (30S-enriched sites by region), B6 (sites ranked by 30S/70S, positions of the uRBS), B7 (SD-like motifs in the uRBS against background; needs `09_usd/`), B8 (genes ranked by 30S/70S in PreStart, share with AGGAG; needs the genome), C1 (read ends around the start codon, genotypes overlaid), C2 (uRBS per genotype against the wild type at the same depth), C3 (the wild-type `uRBS_fdr` sites in each mutant), C4 (overlap of the wild-type FarUTR sites with the 806 uRBS of 30S-seq, and what became of those uRBS here; needs the 30S-seq supplementary table `media-2.xlsx`, bioRxiv 10.1101/2025.04.04.647229, as sixth argument, and readxl), C5 (accessibility of the WT sites, step 17) and C6 (anti-SD pairing against the cost of opening it, steps 16–17); C5 and C6 are drawn only when the results have `10_access/`; C7 (conservation of SD-like motif positions per genome, step 19) and C8 (excess conservation per motif, uSD against the other motifs) only when they have `12_conservation/`.

`report/report.py` (Python >= 3.6, standard library only) then writes the final report from the same results folder and the figures:

```bash
python3 report/report.py results            # figures from results/figures, writes results/report/
```

It gives `30s_footprint_report.html`, one self-contained file (figures, fonts and the workbook embedded; opens without a server) with an EN / FR switch and a light / dark switch (also `?lang=fr` and `?theme=dark` in the address): key findings, the workflow of steps 7–20 with what each step does, an analogy and its result here, a graphical abstract of the hypothesis with the step that tests each part, eight schematics of the ideas (what a read is, the regions of a 5′ UTR, how a uRBS is called, comparing at equal depth, anti-SD pairing and its shuffle control, accessibility with the G+C correction and dG_total, conservation of the uSD position, how the candidates are ranked; `report/concepts.py`, inline SVG), the figures by question, a card for each of the ten wild-type FarUTR `uRBS_fdr` (map of the 5′ region with the 30S-seq uRBS, sequence with the paired bases, evidence and percentiles), the ranked candidates as a table to search, filter and sort, how sturdy each result is (effect, n, p, draws, composition control and a reading: solid, fragile, control, not supported or no power) with every measure over the seeds, limits, and versions. The report of the Pyrene run is online (link at the top). It also writes `30s_footprint_supplementary.xlsx` (`report/xlsx_writer.py`): every table of the analysis, one sheet each, with a cover sheet. Figure captions stay in English. C4 also writes `C4_overlap_counts.tsv` and `C4_30Sseq_uRBS_matches.tsv` in the figures folder, which the report reads.

### Outputs

| Folder | Content |
|---|---|
| `00_reference/` | chromosome sizes, removed ncRNA set (`contaminants.bed`, `.fa`, and `contaminants.tsv` describing each feature), `reference_report.txt` |
| `01_trimming/` | cutadapt reports |
| `02_rrna/` | ncRNA removal reports (reads per type); `ncrna_counts.tsv`: reads per ncRNA feature, named by gene, with product and note (initiator vs elongator tRNA-Met); `per_sample/` |
| `03_alignment/` | final BAM + index, alignment reports |
| `04_footprint_qc/` | `footprint_lengths.tsv`, `footprint_lengths_report.txt` |
| `05_pileup/` | bedGraph: 5′, 3′ and coverage, per strand |
| `06_tracks/` | bigWig |
| `07_start_windows/` | `start_windows.bed`; `gene_regions.tsv` (reads per gene and region); `metagene_5p.tsv`, `metagene_3p.tsv` (reads per length and offset); `ends_2d.tsv` (5′ vs 3′ offsets); `per_sample/` with the per-read tables |
| `08_urbs/` | `gene_tss.tsv` (TSS and 5′ region of each gene), `tested_genes.tsv` (every gene tested per genotype, with its Start reads and number of sites), `urbs_sites.tsv` (every site tested, with counts, ratios, the uRBS call, per-gene permutation p- and q-values under the position and label nulls, and `uRBS_fdr`), `per_genotype/`; `genotypes/`: `rarefaction.tsv` (uRBS of the reference at the depth of each genotype) and `site_comparison.tsv` (reference sites counted in each genotype) |
| `09_usd/` | `usd_sites.tsv` (every site and background window: sequence, dG with the anti-SD, paired offsets, dG of its shuffled copies, dG_excess), `usd_summary.tsv` (per genotype, region and class against background), `usd_windows_report.tsv` |
| `10_access/` | `access_sites.tsv` (every site and background window: G+C, anti-SD duplex, `acc`, `dG_open`, `dG_open_gc`, energy to open the paired bases, `dG_total`), `access_summary.tsv` (per genotype, region and class against background, and the G+C and length fit of each background), `contexts.tsv` (folded sequence of each gene: first offset and length); step 17b: `start_access.tsv` (start region of every tested gene per genotype: group no_site / site / uRBS / uRBS_fdr, `acc_start`, `dG_open_start`, `dG_open_start_gc`), `site_vs_start.tsv` (every window minus the start region of its gene), `start_summary.tsv` (tests between genes and within the mRNA) |
| `11_motifs/` | `motif_sets.tsv` (sets per genotype: sites, background windows and mean G+C of each), `motif_summary.tsv` (every motif: genotype, set, control, consensus, width, sites, E-value, SD-like, A+U), `streme/<genotype>.<set>.<control>/` (STREME text and HTML output) |
| `12_conservation/` | `orthologs.tsv` (every ortholog: genome, *E. coli* locus, ortholog locus, identity, strand, start codon and the 420 nt upstream), `ortholog_metrics.tsv` (per genome: proteins with a hit, orthologs, paralogs left out), `conservation_motifs.tsv` (every motif and genome: group, sequence, score, end, conserved, expected), `conservation_summary.tsv` (per genotype, threshold, group and genome: motifs, motifs with an ortholog, conserved, expected, observed / expected, z; pooled over the gradient; Mann-Whitney between groups; genes with an ortholog) |
| `13_candidates/` | `candidates.tsv`: every uRBS with the evidence of steps 15–19, percentiles, score and rank (step 20) |
| `seeds/seed_<n>/` | for seeds 2 to `--seeds`: `usd_summary.tsv`, `access_summary.tsv`, `start_summary.tsv` and `motif_summary.tsv` of that draw |
| `reports/` | `seed_summary.tsv` and `motif_seed_summary.tsv`: steps 16–18 over the seeds; `read_summary.tsv`: reads kept at each step; `urbs_summary.tsv`: genes tested, sites, uRBS and uRBS that pass the FDR per genotype, and the FDR of the rule itself; `genotype_comparison.tsv`: sign tests and pooled ratios of the reference sites in each genotype |
| `pipeline_info/` | `software_versions.tsv`, execution report and trace |
| `run_info.txt` | pipeline version, reference, parameters |

## Design rules

- **Nextflow DSL2**, same style as `mag-pipeline`: Docker, Singularity and SLURM profiles; CI with lint and stub runs on GitHub Actions.
- **One launch on the cluster:** `slurm/run_all.sh` downloads the data, checks the environment, runs or resumes the pipeline and writes the report. No separate jobs per stage.
- `#SBATCH --mail-type=BEGIN,END,FAIL` in every job.
- Every stage writes a short `*_report.txt`, small enough to download with FileZilla.
- `run_info.txt` with tool versions, reference and dates.
- `standard` partition (2000 MB per CPU); retries go to `bigmem`. Small data: bigmem should not be needed.
- Folder on Pyrene: `/work/$USER/30s-footprint-pipeline`, about 30 GB at most. No intermediate BAM files kept, only the final ones.
- Final HTML report (R Markdown or Quarto) with the key figures: lengths, metagene around the start codon, IGV examples and the candidate table.

## Roadmap

Figures to produce, and what each one still needs: [docs/figures_plan.md](docs/figures_plan.md).

1. ~~Read the methods of the NAR study~~ (done 02/12/2026: see *Methods of the source study*).
2. ~~Repository skeleton: `main.nf`, `nextflow.config`, `modules/`, `slurm/run_all.sh`, CI with stub runs~~ (done 02/12/2026: steps 7–9 and 11–13).
3. ~~First launch on Pyrene: read inspection (adapter, lengths, UMIs) and steps 7–13 end to end with the 6 samples~~ (done 02/12/2026: TruSeq Small RNA adapter in 94–97 % of reads, no UMIs; 12–14 nt reads align).
4. Steps 14–16 written and run on Pyrene (02/12/2026, runs 680912 and 682436, `run_all_report.txt`). Figures below are from that run; earlier local tests gave slightly different values (65 WT `uRBS_fdr`, other p-values), and the Pyrene run is the reference.
   - **Depth.** After ncRNA removal, 2.06 M aligned 30S reads in WT against 130 k in ΔrbfA and 265 k in ΔksgA (70S: 1.67 M, 536 k, 386 k). Genes tested in step 15 (≥ 10 30S Start reads): 449 WT, 52 ΔrbfA, 76 ΔksgA.
   - **Step 15 (uRBS).** WT: 105 uRBS by the rule in 86 genes (34 FarUTR, 71 PreStart), of which 66 pass the FDR (`uRBS_fdr`: 10 FarUTR, 56 PreStart). ΔrbfA: 3 uRBS, 3 `uRBS_fdr` (PreStart). ΔksgA: 4 uRBS, 3 `uRBS_fdr` (FarUTR). The rule alone has an FDR of 0.93 in WT. Positive controls: *focA* has too few reads in these data (8 in 30S WT) to be tested.
   - **Step 15b (genotypes).** At matched depth WT gives 6–14 `uRBS_fdr` against 3 in ΔrbfA, and 12–24 against 3 in ΔksgA (10 subsamples each): fewer sites in the mutants is not only depth. The 66 WT sites in each mutant: in ΔksgA site / Start goes up in 24 of 35 sites (sign test p = 0.041) but site / window does not change (27 up of 47, p = 0.38), so the rise may come from the lower Start signal; in ΔrbfA site / window goes down in 24 of 35 (p = 0.041) and site / Start does not change (p = 0.48).
   - **Step 16 (anti-SD).** In WT the `uRBS_fdr` sites pair with the anti-SD better than background: FarUTR (n = 10) median dG −7.4 against −2.5 kcal/mol (p = 2·10⁻⁴), PreStart (n = 56) −6.5 against −3.95 (p = 9·10⁻¹³). After the composition control the difference shrinks: dG_excess p = 0.093 (FarUTR) and 0.075 (PreStart) with seed 1. Over 10 seeds (run 688932) the FarUTR difference holds in 8 (median p = 0.031, range 0.011–0.11) and the PreStart one in 3 (median p = 0.081, range 0.019–0.22), while the dG difference holds in all 10: in FarUTR part of the pairing goes beyond composition; in PreStart most of it follows G+C.
5. Step 17 (accessibility): written 02/12/2026, tested locally with the step 16 tables of the Pyrene run (RNAplfold 2.7.0, 351 genes folded, 10 318 windows, about 2 min). In WT the FarUTR `uRBS_fdr` sites are less accessible than background (median `acc` 0.35 against 0.47, p = 0.006), but as much as their G+C predicts (`dG_open_gc` p = 0.41); the PreStart `uRBS_fdr` sites are somewhat more open than their composition predicts (`dG_open_gc` −0.80 against −0.11 kcal/mol, p = 0.019). Duplex and opening together (`dG_total`) favour the PreStart `uRBS_fdr` sites over background (−4.0 against −1.8 kcal/mol, p = 6·10⁻⁹) and only marginally the FarUTR ones (−3.0 against +0.1, p = 0.055, n = 10). Step 17b (start region −20..+14 of all 449 WT genes tested, 104 of them without sites; tested on Pyrene with the run tables, step 17 unchanged): the genes with a FarUTR `uRBS_fdr` have a start region harder to open than their G+C predicts, against genes without sites (`dG_open_gc` +1.57 against −0.42 kcal/mol, p = 0.033, n = 10) and, weaker, against genes with sites (p = 0.074); by the rule (n = 24) p = 0.074 and 0.13. The medians rise from genes without sites (−0.42) to genes with sites (−0.17), PreStart uRBS (+0.28) and FarUTR uRBS (+1.07): the direction of the hypothesis, without multiple-testing correction. Within the mRNA the FarUTR uRBS are less accessible than the start of their own gene (`acc` −0.14, 31 of 34 below, signed-rank p = 7·10⁻⁶, and more than background, p = 4·10⁻⁵), but not after the G+C control (p = 0.95): the uRBS themselves are not open side doors. Over the 10 seeds of step 16 (run 688932): the FarUTR `acc` difference (p ≤ 0.007), the PreStart `dG_open_gc` (median p = 0.013) and `dG_total` (p ≤ 2.2·10⁻⁸) hold in all 10; the FarUTR `dG_total` in 1 (median p = 0.055); the PreStart `acc` in 3. The tests of step 17b between genes and the within-mRNA signed-rank test of `acc` do not depend on the draw (same p in every seed); the within-mRNA `dG_open_gc` test does, through its G+C fit (p = 0.84–0.99).
6. Step 18 (motifs): written 02/12/2026, tested on Pyrene with the step 16 tables of the run (STREME 5.5.9, 21 runs in 41 s). In WT the PreStart sites carry Shine-Dalgarno motifs against background (DHCWGGAGD, E = 2·10⁻⁶, 143 of 329 sites), which survive the G+C matching (GGAGK, E = 2·10⁻⁸) and the dinucleotide shuffle (UMAGGAG, E = 0.012). The FarUTR sites show no SD-like motif under any control, only a G+C-rich one (CGGGC, E = 0.016 against background, 0.048 after G+C matching). The 66 WT `uRBS_fdr` (56 of them PreStart) give CAGGAC against background (E = 0.042), not after G+C matching. ΔksgA PreStart: GGAGAGUVGM against background (E = 2·10⁻⁴), GGASA after G+C matching (E = 0.003). Over 10 seeds (run 688932): the WT PreStart SD motif holds against background and after G+C matching in all 10 (GGAGK the most frequent, in all 10 after G+C matching), but against the dinucleotide shuffle only in 2, so UMAGGAG in seed 1 was a favourable draw; the WT FarUTR sites give a significant motif in 7 seeds against background and 4 after G+C matching, never SD-like; the WT `uRBS_fdr` give one in 7 seeds against background (SD-like in 5) and 1 after G+C matching; ΔksgA PreStart in 10 against background and 8 after G+C matching, SD-like in 1 and 2. A/U-rich motifs are significant in a few seeds only (WT PreStart after G+C matching and ΔksgA PreStart against background, 3 of 10 each): no consistent sign of an MNase motif artifact.
7. Seeds for steps 16–18 (03/12/2026, run 688932, 27 min): steps 16–18 run with 10 seeds (`reports/seed_summary.tsv`, `reports/motif_seed_summary.tsv`). Seed 1 reproduces the earlier run in WT, so the values in items 4–6 are seed 1, with the number of seeds that hold them added. See the *Seeds* row of the steps table.
8. Step 19 (conservation): written 03/12/2026, tested on Pyrene with the step 15 tables of the run (job 689969, 2 min: DIAMOND about 8 s per genome). In every genome ≥ 99.3 % of the orthologs have a start codon at the annotated position; 392–433 of the 449 WT genes tested have an ortholog in the gradient, 181 in *Synechocystis*. WT, score ≥ 4, pooled over the 11 genomes of the gradient: the canonical SD is conserved 2.48 times more than chance (3086 of 3269 motif–genome pairs, 319 motifs) and holds across the gradient (2.33–2.54; 1.51 in *Synechocystis*); the other FarUTR motifs of all tested genes 1.93 (126 motifs), falling from 2.4 in *Escherichia* to 1.4–1.6 in *Serratia*, *Yersinia* and *Pectobacterium*; the uSD 2.27 (11 motifs; `uSD_fdr` 2.42, 6 motifs), above the other motifs at intermediate distance (2.1–3.1 against 1.6–1.9 in *Klebsiella*, *Enterobacter*, *Kluyvera*, *Cronobacter*), equal in the outgroups and 0 of 6 in *Synechocystis*. Excess per motif (Mann-Whitney): canonical against the other FarUTR motifs p = 4·10⁻³³ (the control works); uSD against them p = 0.33, against the other motifs of the same 5′UTRs p = 0.12 (6 motifs). With weak motifs too (score ≥ 3): uSD against the same 5′UTRs p = 0.044, `uSD_fdr` against all p = 0.054, without multiple-testing correction. No clear evidence that the uSD position is more conserved than other SD-like motifs of the 5′UTRs; with 11 uSD only a large difference could be detected. Figures C7 and C8.
9. Step 20 (ranked candidates): written 03/12/2026, tested locally with the tables of run 699521: 105 WT uRBS (34 FarUTR, 71 PreStart), 4 ΔksgA, 3 ΔrbfA. WT FarUTR, first five (all `uRBS_fdr`): *ompF* (−59, AGGU, the uSD conserved in the 5 genomes with an ortholog), *gltB* (−128, AGGGGG, 10 of 11 genomes), *rpsJ* (−54, AGGAG, 11 of 11), *rplJ* (−138), *mdtU* (−69). The two genes validated in 30S-seq: *focA* is not tested (8 30S reads at its start), *skp* has a PreStart uRBS by the rule only (−22, AGGAG; rank 61 of 71) because its 5′UTR from the RegulonDB TSS is 27 nt, so no FarUTR site can be called there.
10. Comparison with 30S-seq (figure C4, 03/12/2026, Table 3 of its supplement: 806 uRBS in 497 genes): of the WT FarUTR sites, 7 of 10 `uRBS_fdr` and 14 of 24 rule-only uRBS overlap a 30S-seq uRBS in the same gene, against 131 of 351 other sites (Fisher p = 0.048 and 0.051): the uRBS called here fall on 30S-seq uRBS about twice as often as other 30S sites, in an independent dataset. Of the 191 30S-seq uRBS in genes tested here, 121 are seen as a site of step 15 (24 of them uRBS), 63 have no site and 7 lie upstream of the 5′ region used here; 615 are in genes not tested here (too few reads or no TSS). *focA* is not tested here, and *skp* is a 30S-seq longRBS (−42 to −4).
11. ~~The full report~~ (03/12/2026): `report/report.py`, HTML in English and French with the supplementary workbook.

## Citation

If you use this pipeline, please cite the release you ran, archived on Zenodo:

> Puriel Hernández, A. (2026). *30s-footprint-pipeline* (version 1.0.0) [Computer software]. Université de Pau et des Pays de l'Adour. https://doi.org/10.5281/zenodo.24780691

DOI of version 1.0.0: [10.5281/zenodo.24780691](https://doi.org/10.5281/zenodo.24780691). To cite all versions, use [10.5281/zenodo.24780690](https://doi.org/10.5281/zenodo.24780690), which always resolves to the latest release.

GitHub shows the same reference under *Cite this repository* (from `CITATION.cff`). Please also cite the source datasets and the tools listed in `results/pipeline_info/` of your run.

## Open questions

### What step 15 depends on

1. **Earlier steps.** Step 14 (start windows). Step 10: without UMIs, PCR duplicates inflate upstream peaks. Steps 11–12: which footprint end is used. In these data the 30S 3′ end (leading edge) stays at the start codon, which makes it the best candidate.
2. **Coverage.** "30S ≥ Start" only makes sense in genes with a clear start peak. "30S/70S ≥ 5" becomes infinite where the 70S has no reads upstream. A pseudocount and a minimum number of 30S reads at the site are needed: with a pseudocount of 1, the threshold of 5 is met by 5 reads.
3. **Normalisation.** Without input only library depth is available, and the global 30S/70S balance changes in ΔrbfA and ΔksgA. A fixed threshold is not comparable across genotypes. Done (15b): the mutants are not called on their own; the number of uRBS is compared with the reference subsampled to their depth, and the strength of the reference sites with two depth-free ratios (site / Start and site / window), since the Start signal itself changes in the mutants.
4. **FDR background.** Done with permutations within each gene, which keep its coverage, its 5′UTR and its Start reads: the reads are moved uniformly in the 5′UTR (position null) or their 30S/70S labels are shuffled (label null). The uniform position null ignores sequence and mappability biases, so its FDR may still be optimistic.
5. **Positive controls.** The *focA* uRBS was described with 30S-seq, a different protocol. Missing it here does not prove the pipeline wrong. A wider list of controls from the literature is needed.

Set for now (to revisit): ≥ 10 30S Start reads per gene, pseudocount 1 and ≥ 10 30S reads per site. Normalisation across genotypes and the FDR background are written (15b and the permutations of step 15). Still open: the alignment filter, MAPQ ≥ 20 and ≥ 13 nt as in the 30S-seq preprint, or ≥ 12 nt as in the NAR study.

### Replicates and supporting data (ENA search, 02/12/2026)

Search by study title (`tax_tree(562)`; 30S, small subunit, initiation, ribosome profiling, Ribo-seq, footprint, retapamulin, Onc112, translation complex, ribosome): 85 studies. **No other in vivo 30S footprint dataset with replicates.** The search has gaps: PRJNA506724 itself did not come up with these terms. Tables: `docs/ena_search/ena_studies.tsv` (one study per line) and `docs/ena_search/ena_runs.tsv` (every run).

Excluded: PRJNA286766 (= GSE69782, in vitro with randomised libraries) and PRJNA414663 (DMS probing of 30S rRNA, not mRNA footprints).

Candidates, from ENA metadata (**read their methods before using them**):

| Study | What | Replicates | Use |
|---|---|---|---|
| PRJNA789173 | INRI-seq (2022): initiation complexes in a cell-free system, *E. coli* K-12 | 5 untreated, ~20 M each | reproducibility of the start peak and of the rule, with real variance. In vitro |
| PRJNA560549 | Saito 2020: initiation without SD–anti-SD pairing. Ribo-seq and Ribo-RET with MS2-tagged ribosomes, plus RNA-seq. MG1655 | 2–3 lysates | start sites, RNA-seq input, anti-SD control for step 16 |
| PRJNA263742 | LepA (2014): Ribo-seq plus total RNA, BW25113 | 3 | 70S background with replicates and input |
| PRJNA1126309 | Ribosome collisions (2024): Ribo-seq, MG1655, NextSeq | 2 | 70S background, same strain and platform |
| PRJNA503765 / PRJNA509509 | Ribo-RET / Onc112 | n = 1 | list of real start sites |
| PRJNA770675 | Kasugamycin (2022): Ribo-seq plus mRNA-seq, several doses | n = 1 per dose | RBS context; links to ΔksgA |
| PRJNA649104 | S1 (2023): S1-dependent extended footprints | some in pairs | long footprints and upstream 30S binding |

Plan: INRI-seq for initiation replicates, LepA and collisions for the 70S background, Saito 2020 for input and start sites in MG1655, and pseudo-replicates of our own data (each library split at random into two halves). Pseudo-replicates measure stability to sampling, not biological variability.
