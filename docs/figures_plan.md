# Figures plan

Which figures the pipeline can produce once it has run, where each one comes from, and what is still missing to make it. Written 02/12/2026, before the first run on real data.

Sources:
- **NAR**: Sharma & Anand, *Nucleic Acids Res* 2019 (doi 10.1093/nar/gkz825). Same data as this pipeline, so its sequencing figures can be **replicated**.
- **30S-seq**: Jagodnik et al., bioRxiv 2025 (doi 10.1101/2025.04.04.647229). Different data (Free-30S, T-30S and 70S fractions, 3 biological replicates, RNA-seq). Its figures can only be **adapted**: same kind of panel, our data, and the differences stated on the figure.

Every figure states n = 1 per condition in its legend.

## A. Replications of the NAR sequencing figures (same data)

| ID | NAR panel | What | Pipeline output | Missing | Status |
|---|---|---|---|---|---|
| A1 | Fig. 3C, D | Density of footprint lengths, 30S and 70S, one line per genotype | `04_footprint_qc/footprint_lengths.tsv` | — | **done** (`report/figures.R`, 02/12/2026) |
| A2 | Fig. 4A–D | Metagene: 5′ ends (A, B) and 3′ ends (C, D) of footprints relative to the start codon (P site on its first base), by footprint length; point size and colour = frequency; only lengths × positions with ≥ 100 reads | BAM (step 9) | plotting script: `07_start_windows/metagene_5p.tsv`, `metagene_3p.tsv` | **done** (`report/figures.R`, 02/12/2026): WT figure and all samples |
| A3 | Fig. 5A | Initiator (tRNA-fMet: *metZ, metW, metV, metY*) vs elongator tRNA reads, RPM, 30S vs 70S, by genotype | `02_rrna/ncrna_counts.tsv` | reads per ncRNA feature, named by gene; the `note` column tells initiator (`tRNA-initiator Met(CAU)`) from elongator tRNA-Met. Multimapped reads count once, on one copy (Bowtie2 default) | **done** (`report/figures.R`, 02/12/2026). The 30S/70S reversal in the mutants holds in RPM but not as a share of tRNA reads (see the caption) |
| A4 | Fig. 5C, D | Footprints along the plasmid AGG-*gfp* mRNA | — | sequence of pAGG-GFP-8R (not public, as far as we know). Optional | blocked |

Figs. 1, 2, 6 and 7 of the NAR study are wet lab (reporters, kinetics, polysome profiles): not reproducible here.

Expected from the paper, to check against: 30S footprints peak at ~14 nt (12–20 nt), 70S at ~15, 30 and 40 nt. In the 5′ UTR the 30S 3′ end stays at the start codon while the 5′ end moves upstream with footprint length. Both signatures change in ΔrbfA and ΔksgA. Fewer footprints in the mutants.

## B. 30S-seq figures adapted to these data

| ID | 30S-seq panel | What | Missing | Caveat on the figure |
|---|---|---|---|---|
| B1 | Fig. 1c | Share of reads in rRNA, tRNA and mRNA regions (5′UTR, Start, ORF, Stop), 30S vs 70S, by genotype | **done** (03/12/2026): trimmed reads by ncRNA type and genome; genome reads of the start windows by region | 30S fraction only, no Free/T split; ORF = first 100 nt only (step 14 windows), no Stop |
| B2 | Fig. 1d, e; 3d, g; 4c, f | Gene profiles, 30S over 70S, with ORF and TSS arrows: *sodB, tisB, focA, skp, alx, ucpA* | **done** (03/12/2026), WT, −250 to +100, from the per-read tables of step 14 (no rtracklayer in the local R); uRBS shaded | single replicate: no min–max band; *tisB* and *focA* have few reads; no confirmed TSS for *alx* |
| B3 | Fig. 1f | Global footprint: 30S and 70S coverage around the start codon, first genes of operons with ≥ 15 fragments at the TIR, every gene weighted equally | **done** (03/12/2026): operons from RegulonDB `TUSet.gff3` (third argument of `figures.R`; first gene of a unit and inside no other unit of its strand: 1269 genes); TIR = PreStart + Start 30S reads | selection on TIR reads raises the peak, more in the shallow mutants |
| B4 | Fig. 2 | **2D heatmap**: position of the 5′ end vs position of the 3′ end of each footprint, relative to the start codon, with 1D projections; one panel per fraction and genotype | **done** (03/12/2026): `B4_ends_2d` and `B4_projections` (separate figure: no patchwork in the local R) | MNase bias at +2 (fewer ends there), also seen here |
| B5 | Ext. Data Fig. 7 | Number of sites with 30S/70S ≥ 5 per region (FarUTR, PreStart, Start) | **done** (03/12/2026): sites with ≥ 10 30S reads; Start = start codon of each tested gene | not normalised for depth: the mutant counts mostly reflect it |
| B6 | Fig. 3e, f; 4a | uRBS ranking by 30S enrichment, and positions of uRBS relative to the start codon | **done** (03/12/2026): `B6_ranking_WT`, `B6_positions` | enrichment = 30S/70S, not normalised to RNA levels (no RNA-seq); the highest FarUTR ratios are rule-only uRBS that fail the FDR |
| B7 | Fig. 4i, j | SD-like motifs (weak, mild, strong) in uRBS vs all FarUTR sequence, with hypergeometric test; distribution of motif types | **done** (03/12/2026): `B7_sd_motifs_WT`, `B7_sd_types_WT`; best match to AGGAGGU (consensus assumed: the preprint does not give it) in the windows of step 16 against their background; WT FarUTR uRBS strong SD 9-fold (p = 5·10⁻⁵), uRBS_fdr 16-fold (p = 8·10⁻⁴) | background matched in length and region, not composition |
| B8 | Fig. 3b, c | Ranking of mRNAs by 30S in PreStart or FarUTR, with % of AGGAG SD per group of 50 | **done** for PreStart (03/12/2026): `B8_prestart_ranking_WT`, needs the genome FASTA; no trend (Mann-Whitney p = 0.87), unlike 30S-seq | no Free/T-30S ratio: 30S/70S stands in |

Not adaptable: Fig. 1b (PCA of replicates and RNA-seq), toeprints and β-galactosidase assays (Fig. 4d, e, g, h).

### Definitions to reuse from the 30S-seq methods

- Regions, relative to the translation start: **Start** = reads containing the whole first codon; **Stop** = reads containing the whole last codon; **ORF** = reads inside the ORF, not Start or Stop; **FarUTR** = reads between the TSS and position −20; **PreStart** = reads with their 3′ end between −19 and +2.
- Quantification: unique reads (MAPQ ≥ 20) for mRNA; unique and multimapped reads for rRNA, tRNA and SsrA.
- Peaks: `scipy.signal.find_peaks` on the pileup of each 5′UTR, minimum height 10 % of the reads at the start codon. Covered regions of 15–45 nt. uRBS = 5′UTR site (upstream of +3) with 30S ≥ Start of the same mRNA **and** 30S/70S ≥ 5. Sites with a 3′ end at or before −20 are FarUTR; after −20 are PreStart.
- Alignment: Bowtie2 `-D 15 -R 3 -N 0 -L 15 -i S,1,0.50`, reads < 13 nt removed after alignment, rRNA filter against the seven rRNA operons only.
- Annotation: GFF, TSS and operons from EcoCyc.

## C. Figures for our own question (WT vs ΔrbfA vs ΔksgA)

| ID | What | Missing |
|---|---|---|
| C1 | Metagene of 30S 3′ and 5′ ends, WT and mutants overlaid: does the queuing of 30S upstream of the start codon change? | **done** (03/12/2026): `C1_metagene_genotypes`, share of each library's read ends (summed over lengths), 30S and 70S; 30S 3′ ends at −20 or upstream: WT 49 %, mutants 56 % |
| C2 | Number and position of uRBS per genotype; Venn of uRBS-containing mRNAs WT / ΔrbfA / ΔksgA (in the style of 30S-seq Fig. 4b) | **done** (03/12/2026): `C2_urbs_genotypes`, uRBS and uRBS_fdr per genotype against the WT subsampled to each mutant's depth (15b); the Venn is replaced by the gene lists in the caption (3 and 4 genes in the mutants) |
| C3 | Per-site 30S/Start percentile, WT vs each mutant (scatter), sites present in only one genotype highlighted | **done** (03/12/2026): `C3_sites_in_mutants`, the 66 WT uRBS_fdr sites in each mutant, log2 site / Start against log2 site / window (both measures of 15b), Fisher p, region and reads |
| C4 | **Overlap with the 806 uRBS of 30S-seq**: how many are recovered in an independent dataset, by distance to the start codon; *focA* −213 and *skp* as named examples | **done** (03/12/2026) from Table 3 of the 30S-seq supplement (`media-2.xlsx`, sixth argument of `figures.R`; not in the repo): `C4_overlap_30Sseq_WT` (WT FarUTR sites on a 30S-seq uRBS: uRBS_fdr 7/10, rule-only 14/24, other sites 131/351; Fisher p = 0.048 and 0.051), `C4b_30Sseq_recovery_WT` (fate of the 191 30S-seq uRBS in genes tested here: 10 uRBS_fdr, 14 rule-only, 97 other sites, 63 no site, 7 upstream of our 5′ region; 615 in genes not tested) and `C4_30Sseq_uRBS_matches.tsv`. *focA* is not tested here; *skp* is a 30S-seq longRBS (−42 to −4), not a uRBS |
| C5 | Accessibility of the WT sites (uRBS_fdr, uRBS, other sites) against matched background, FarUTR and PreStart: mean P(unpaired), opening energy minus its G+C fit, anti-SD duplex + opening; Mann-Whitney p | **done** (`report/figures.R`, 02/12/2026, from `10_access/`, step 17) |
| C6 | Anti-SD duplex (step 16) against the energy to open the paired bases (step 17), WT: background binned, uRBS and uRBS_fdr as points, lines of equal dG_total | **done** (`report/figures.R`, 02/12/2026) |
| C7 | Conservation of the SD-like motif position in the orthologs of 11 Enterobacterales and *Synechocystis*, WT: observed / expected per genome, ordered by distance to *E. coli*; canonical SD, uSD, other motifs of the same 5′UTRs and of all genes | **done** (`report/figures.R`, 03/12/2026, from `12_conservation/`, step 19) |
| C8 | Excess conservation per motif over the gradient (conserved − expected, per genome with an ortholog), by group, with the Mann-Whitney tests of step 19 | **done** (`report/figures.R`, 03/12/2026) |

C4 is the strongest validation figure: independent data and protocol, same biological claim. With n = 1 it is presented as recovery, not as a test.

## What the pipeline needs for these figures

1. ~~**Step 8 keeps its alignments and names features by gene**~~ (written 02/12/2026: `02_rrna/ncrna_counts.tsv`, with ssrA added by gene name through `--remove_genes`). Gives A3 and the ncRNA part of B1.
2. ~~**Step 14: per-read table** around annotated start codons~~ (written 02/12/2026: `modules/start_windows.nf`). Gives the per-read table, reads per gene and region, metagene and 2D tables (A2, B3, B4, B8, C1).
3. **TSS and operon annotation** (B2, B3, step 15). EcoCyc needs a licence. Public alternatives: RegulonDB (TSS and operons) or dRNA-seq TSS maps of MG1655. Decide and record the source in `run_info.txt`.
4. **30S-seq uRBS list** (C4): get Table 3 from the 30S-seq supplementary material.
5. **Alignment settings.** The 30S-seq settings (above) differ from ours (`--very-sensitive`, MAPQ ≥ 10, ≥ 12 nt). Two options: copy them for comparability with 30S-seq (C4), or keep the NAR-driven 12 nt to keep the 12–13 nt 30S footprints. To decide after the first run, from the length table.
6. **Figure code**: one R/Quarto report (`report/`), ggplot2, the same colours for each genotype in every figure (WT, ΔrbfA, ΔksgA) and for each fraction (30S, 70S). Figures saved as PDF and PNG.

## Order

1. After the first run: **A1** (lengths) and the read summary. Checks the data against the paper.
2. Step 14 + per-read table: **A2, B4, C1** (metagene and 2D heatmap). These are the figures that show the 30S biology.
3. Step 8 change: **A3, B1**.
4. Annotation (TSS, operons) and step 15: **B2, B3, B5, B6, C2, C3**.
5. 30S-seq uRBS list: **C4**.
6. Step 16: **B7**.
