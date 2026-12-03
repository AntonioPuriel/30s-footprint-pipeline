#!/usr/bin/env Rscript
# Figures from the pipeline results (docs/figures_plan.md).
#
# Usage: Rscript report/figures.R <results dir> [<output dir>] [<RegulonDB TUSet.gff3>] [<genome FASTA>] [<panel>]
#                                [<30S-seq supplementary table>]
#   output dir: <results dir>/figures by default
#   TUSet.gff3: RegulonDB transcription units, for B3 (first genes of operons);
#   B3 is skipped without it. A tu_source.txt next to it (date, md5) goes in the caption.
#   genome FASTA: the reference of the run, for B8 (sequence of each PreStart region).
#   panel: the genomes of step 19 (assets/conservation_panel.tsv by default), for C7.
#   30S-seq supplementary table: media-2.xlsx of Jagodnik et al. 2025 (bioRxiv
#   10.1101/2025.04.04.647229), Table 3 (uRBS), for C4; needs readxl. C4 is skipped without it.
#
# Writes each figure as PDF and PNG, with a caption in <id>.caption.txt.
#   A1  footprint length density, 30S and 70S, one line per genotype (NAR Fig. 3C, D)
#   A2  metagene of 5' and 3' ends around the start codon, by footprint length
#       (NAR Fig. 4A-D): WT in the main figure, every sample in A2_all_samples;
#       A2b the same WT map without read cutoff, each length on its own scale
#   A3  initiator vs elongator tRNA reads, 30S and 70S, by genotype (NAR Fig. 5A)
#   B1  where the reads go: ncRNA, genome and start-window regions (30S-seq Fig. 1c)
#   B2  coverage along named genes, 30S over 70S, wild type (30S-seq Figs. 1d-e, 3d, 3g, 4c, 4f);
#       needs 07_start_windows/per_sample/*.reads_at_starts.tsv.gz
#   B3  mean footprint coverage around the start codon of first genes of operons (30S-seq Fig. 1f)
#   B4  2D map of footprint 5' vs 3' ends around start codons, and its projections (30S-seq Fig. 2)
#   B5  sites with 30S/70S >= 5 by region (30S-seq Ext. Data Fig. 7)
#   B6  wild-type sites ranked by 30S/70S, and positions of the uRBS (30S-seq Figs. 3e-f, 4a)
#   B7  SD-like motifs (weak, mild, strong) in the uRBS against background (30S-seq Fig. 4i, j);
#       needs 09_usd/usd_sites.tsv (step 16)
#   B8  genes ranked by 30S/70S in PreStart, with the share carrying AGGAG per group of 50
#       (30S-seq Fig. 3b); needs the genome FASTA
#   C1  30S and 70S read ends around start codons, genotypes overlaid (share of each library)
#   C2  uRBS per genotype, against the wild type subsampled to the depth of each mutant (step 15b)
#   C3  the wild-type uRBS_fdr sites in each mutant: site / Start and site / window (step 15b)
#   C4  wild-type FarUTR sites on a 30S-seq uRBS, by class; C4b what became of each 30S-seq uRBS here
#   C5  accessibility of the wild-type sites against matched background (step 17)
#   C6  anti-SD pairing against the energy to open the paired bases (steps 16-17)
#   C5 and C6 are drawn only when the results have 10_access/ (step 17).
#   C7  conservation of SD-like motif positions in related genomes, per genome (step 19)
#   C8  excess conservation per motif: uSD against the other SD-like motifs (step 19)
#   C7 and C8 are drawn only when the results have 12_conservation/.
#
# Needs R >= 4.1 with ggplot2, data.table and scales; ragg and systemfonts
# for the PNG files with the report fonts (report/fonts), if installed.

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript report/figures.R <results dir> [<output dir>] [<TUSet.gff3>] [<genome FASTA>] [<panel>] [<30S-seq media-2.xlsx>]")
results <- normalizePath(args[1], mustWork = TRUE)
outdir  <- if (length(args) >= 2) args[2] else file.path(results, "figures")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- Style: the palette and fonts of the author's portfolio ----
# Olive, rust and neutral grey on light surfaces; Literata for titles, IBM Plex
# Sans for the rest. The categorical colours are those hues stepped apart in
# lightness so that they stay apart with colour blindness (dataviz validator,
# all pairs: worst deltaE 11.8 protan, 17.9 normal vision). The light rust is
# below 3:1 on white: the line type and the legend carry identity too.
palette_fp <- c(
    fg      = "#1d2419",   # text
    muted   = "#5d6757",   # secondary text, axis labels
    line    = "#d8ddcd",   # grid
    axis    = "#5d6757",
    soft    = "#e6ebd6",   # olive highlight (start codon band)
    surface = "#ffffff"
)
genotype_levels <- c("WT", "rbfA", "ksgA")
# Plot labels as plotmath (R < 4.2 on Windows does not draw UTF-8 text).
# In captions "{D}" stands for the Greek Delta: save_figure() writes its UTF-8
# bytes directly, because R < 4.2 on Windows re-encodes non-ASCII text.
genotype_labels <- c(WT = "WT", rbfA = "{D}rbfA", ksgA = "{D}ksgA")
genotype_math   <- c(WT = "WT", rbfA = "Delta*italic(rbfA)", ksgA = "Delta*italic(ksgA)")
genotype_expr   <- parse(text = genotype_math)
genotype_colour <- c(WT = "#4a5a22", rbfA = "#e09068", ksgA = "#7a7f86")   # olive, rust, grey
genotype_line   <- c(WT = "solid", rbfA = "dashed", ksgA = "dotdash")
# Sequential (magnitude): light copper (few reads) -> olive -> dark olive (many).
# Two hues, but lightness falls steadily (OKLab L 0.85 -> 0.35), so it reads as
# one scale of magnitude, not as a diverging one.
ramp <- c("#f3c3a5", "#e09068", "#b8804a", "#8a7d3c", "#5b6e2c", "#33401a")

# Fonts: the TTF copies in report/fonts (SIL OFL 1.1) are registered for the
# PNG files (ragg). The PDF device of R only sees fonts installed in the
# system: without Literata and IBM Plex Sans installed, the PDF falls back to
# the default sans.
script_dir <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f) == 1) dirname(normalizePath(f)) else "report"
})
font_dir   <- file.path(script_dir, "fonts")
font_title <- "sans"
font_body  <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE) && dir.exists(font_dir)) {
    ff <- function(x) file.path(font_dir, x)
    systemfonts::register_font("IBM Plex Sans",
                               plain  = ff("ibm-plex-sans-latin-400-normal.ttf"),
                               bold   = ff("ibm-plex-sans-latin-600-normal.ttf"),
                               italic = ff("ibm-plex-sans-latin-400-italic.ttf"))
    systemfonts::register_font("Literata",
                               plain = ff("literata-latin-400-normal.ttf"),
                               bold  = ff("literata-latin-500-normal.ttf"))
    font_title <- "Literata"
    font_body  <- "IBM Plex Sans"
}

theme_fp <- function(base_size = 9) {
    theme_minimal(base_size = base_size, base_family = font_body) +
        theme(
            text             = element_text(colour = palette_fp[["fg"]]),
            axis.text        = element_text(colour = palette_fp[["muted"]]),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_line(colour = palette_fp[["line"]], linewidth = 0.3),
            axis.line        = element_line(colour = palette_fp[["axis"]], linewidth = 0.3),
            axis.ticks       = element_line(colour = palette_fp[["axis"]], linewidth = 0.3),
            strip.text       = element_text(face = "bold", hjust = 0, colour = palette_fp[["fg"]]),
            legend.position  = "top",
            legend.justification = "left",
            plot.background  = element_rect(fill = palette_fp[["surface"]], colour = NA),
            plot.title       = element_text(family = font_title, face = "bold", size = base_size + 3),
            plot.caption     = element_text(colour = palette_fp[["muted"]], hjust = 0, size = base_size - 1.5)
        )
}

save_figure <- function(plot, id, width, height, caption) {
    pdf_file <- file.path(outdir, paste0(id, ".pdf"))
    png_file <- file.path(outdir, paste0(id, ".png"))
    ggsave(pdf_file, plot, width = width, height = height, units = "mm", device = cairo_pdf)
    if (requireNamespace("ragg", quietly = TRUE)) {
        ggsave(png_file, plot, width = width, height = height, units = "mm", dpi = 300, device = ragg::agg_png)
    } else {
        ggsave(png_file, plot, width = width, height = height, units = "mm", dpi = 300)
    }
    # ASCII text with the UTF-8 bytes of Delta (CE 94) put in place of "{D}"
    txt   <- paste0(paste(strwrap(caption, 100), collapse = "\n"), "\n")
    parts <- strsplit(txt, "{D}", fixed = TRUE)[[1]]
    bytes <- unlist(lapply(seq_along(parts), function(i) {
        c(if (i > 1) as.raw(c(0xce, 0x94)), charToRaw(parts[i]))
    }))
    writeBin(bytes, file.path(outdir, paste0(id, ".caption.txt")))
    message("written: ", pdf_file, ", ", basename(png_file))
}

read_table <- function(...) {
    f <- file.path(results, ...)
    if (!file.exists(f)) stop("missing: ", f)
    fread(f, sep = "\t")
}

as_genotype <- function(x) factor(x, levels = genotype_levels)

# ---- A1: footprint length density (NAR Fig. 3C, D) ----
max_len_plot <- 60
lengths <- read_table("04_footprint_qc", "footprint_lengths.tsv")
lengths[, density := reads / sum(reads), by = sample]
lengths[, genotype := as_genotype(genotype)]
totals <- lengths[, .(reads = sum(reads), mode = length[which.max(reads)]), by = .(sample, subunit, genotype)]
setorder(totals, subunit, genotype)
above  <- lengths[length > max_len_plot, .(share = sum(density)), by = .(sample, subunit, genotype)]
setorder(above, subunit, genotype)
a1 <- ggplot(lengths[length <= max_len_plot],
             aes(length, density, colour = genotype, linetype = genotype)) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~ subunit, nrow = 1, labeller = as_labeller(c(`30S` = "30S fraction", `70S` = "70S fraction"))) +
    scale_colour_manual(values = genotype_colour, labels = genotype_expr, name = NULL) +
    scale_linetype_manual(values = genotype_line, labels = genotype_expr, name = NULL) +
    scale_x_continuous(breaks = seq(10, max_len_plot, 5), expand = expansion(mult = 0.01)) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Footprint length (nt)", y = "Reads (% of the sample)",
         title = "Footprint lengths in the 30S and 70S fractions") +
    theme_fp()

a1_caption <- paste0(
    "A1. Footprint length distribution, as in Sharma & Anand 2019, Fig. 3C-D. Reads aligned to the genome ",
    "(MAPQ >= 10) after adapter trimming and ncRNA removal; each line is one library (n = 1 per condition) ",
    "as a share of its reads. Reads and most frequent length per library: ",
    paste0(totals$subunit, " ", genotype_labels[as.character(totals$genotype)], " ",
           format(totals$reads, big.mark = ",", trim = TRUE), " reads, ", totals$mode, " nt", collapse = "; "),
    ". Lengths above ", max_len_plot, " nt are not drawn (",
    paste0(above$subunit, " ", genotype_labels[as.character(above$genotype)], " ",
           percent(above$share, accuracy = 0.1), collapse = ", "), " of the reads).")
save_figure(a1, "A1_footprint_lengths", 180, 80, a1_caption)

# ---- A2: metagene of footprint ends around the start codon (NAR Fig. 4A-D) ----
min_reads <- 100           # NAR: only length x position cells with >= 100 reads
read_breaks <- c(100, 300, 1000, 3000, 10000)   # one legend for size and colour
x_range   <- c(-60, 40)    # offset from the first base of the start codon
y_range   <- c(12, 50)

read_ends <- function(file, end_label) {
    d <- read_table("07_start_windows", file)
    d[, end := end_label]
    d
}
ends <- rbind(read_ends("metagene_5p.tsv", "5' end"), read_ends("metagene_3p.tsv", "3' end"))
ends[, end := factor(end, levels = c("5' end", "3' end"))]
ends[, genotype := as_genotype(genotype)]
ends <- ends[offset >= x_range[1] & offset <= x_range[2] & length >= y_range[1] & length <= y_range[2]]

# value: the column drawn (reads or rpm); cells below `cutoff` are not drawn
a2_plot <- function(d, facet, value = "reads", cutoff = min_reads, breaks = read_breaks, legend = "Reads") {
    d <- d[get(value) >= cutoff]
    d[, fill_value := get(value)]
    ggplot(d, aes(offset, length)) +
        geom_tile(aes(fill = fill_value), width = 1, height = 1) +
        # start codon: positions 0 to +2, outlined above the tiles
        geom_vline(xintercept = c(-0.5, 2.5), colour = palette_fp[["fg"]], linewidth = 0.25, linetype = "22") +
        facet +
        scale_fill_gradientn(colours = ramp, trans = "log10", labels = label_comma(), name = legend,
                             breaks = breaks) +
        guides(fill = guide_colourbar(barheight = unit(40, "mm"), barwidth = unit(3, "mm"))) +
        scale_x_continuous(breaks = seq(x_range[1], x_range[2], 10), limits = x_range + c(-0.5, 0.5),
                           expand = expansion(0)) +
        scale_y_continuous(breaks = seq(15, y_range[2], 5), limits = y_range + c(-0.5, 0.5),
                           expand = expansion(0)) +
        labs(x = "Position of the read end relative to the start codon (nt; 0 = first base of the start codon)",
             y = "Footprint length (nt)") +
        theme_fp() +
        theme(legend.position = "right", panel.grid.major = element_blank(),
              panel.spacing = unit(5, "mm"),
              panel.background = element_rect(fill = palette_fp[["surface"]], colour = palette_fp[["line"]]))
}

a2 <- a2_plot(ends[genotype == "WT"], facet_grid(end ~ subunit)) +
    labs(title = "Footprint ends around start codons, wild type")
a2_caption <- paste0(
    "A2. Metagene of footprint ends around annotated start codons, as in Sharma & Anand 2019, Fig. 4A-D: ",
    "5' ends (top) and 3' ends (bottom) of reads in the 30S and 70S fractions of the wild type, by footprint ",
    "length. Colour: reads summed over all CDS windows, log scale (", x_range[1], " to +", x_range[2],
    " nt shown); only length x position cells with >= ", min_reads, " reads are drawn. Dashed lines: the start ",
    "codon (0 to +2). Few reads end between +1 and +2 (3' end at +1, 5' end at +2: the T|G of AUG): ",
    "micrococcal nuclease rarely cuts 5' of G, so the white diagonals are a digestion bias, not missing data. ",
    "One library per fraction (n = 1). A read in two overlapping windows counts in both.")
save_figure(a2, "A2_metagene_WT", 180, 150, a2_caption)

# ---- A2b: the map of A2, clean: each length as a share of its own reads ----
# No read cutoff: each row (footprint length) is divided by its own reads, so
# that rare lengths are visible and the eye follows shapes, not depth. One
# sequential hue. Labels say what the eye should find.
clean <- ends[genotype == "WT"]
clean[, share := 100 * reads / sum(reads), by = .(subunit, end, length)]
cap99 <- quantile(clean$share, 0.99)
lab <- data.table(subunit = "30S", end = factor(c("5' end", "3' end"), levels = levels(clean$end)),
                  x = c(-58, -58), y = c(47, 47),
                  text = c("the 5' end moves\nwith the length", "up to ~30 nt, the 3' end\nstays just before the start;\nlonger ones reach into the CDS"))
a2b <- ggplot(clean, aes(offset, length)) +
    geom_tile(aes(fill = share), width = 1, height = 1) +
    geom_vline(xintercept = c(-0.5, 2.5), colour = palette_fp[["fg"]], linewidth = 0.25, linetype = "22") +
    geom_label(data = lab, aes(x, y, label = text), hjust = 0, vjust = 1, size = 2.6, family = font_body,
               colour = palette_fp[["fg"]], fill = "#ffffffd9", label.size = 0, lineheight = 0.95) +
    facet_grid(end ~ subunit) +
    scale_fill_gradientn(colours = c("#ffffff", "#e6ebd6", "#b5c28a", "#6f7f34", "#33401a"),
                         limits = c(0, cap99), oob = squish, name = "% of the reads\nof that length",
                         labels = function(x) paste0(round(x, 1))) +
    guides(fill = guide_colourbar(barheight = unit(40, "mm"), barwidth = unit(3, "mm"))) +
    scale_x_continuous(breaks = seq(x_range[1], x_range[2], 10), limits = x_range + c(-0.5, 0.5), expand = expansion(0)) +
    scale_y_continuous(breaks = seq(15, y_range[2], 5), limits = y_range + c(-0.5, 0.5), expand = expansion(0)) +
    labs(title = "Footprint ends around start codons, wild type: each length on its own scale",
         x = "Position of the read end relative to the start codon (nt; 0 = first base of the start codon)",
         y = "Footprint length (nt)") +
    theme_fp() +
    theme(legend.position = "right", panel.grid.major = element_blank(), panel.spacing = unit(5, "mm"),
          panel.background = element_rect(fill = palette_fp[["surface"]], colour = palette_fp[["line"]]))
a2b_caption <- paste0(
    "A2b. The map of A2 redrawn so that shapes are easier to read: no read cutoff, and each row (footprint ",
    "length) is shown as the share of its own reads at each position, so that rare lengths weigh as much as ",
    "common ones (colour capped at ", round(cap99, 1), " %, the 99th percentile). 30S: the 5' ends form a ",
    "diagonal (they move with the length), while the 3' ends of footprints up to about 30 nt stay just before ",
    "the start codon; longer footprints have their 3' end inside the coding sequence. The 70S fraction shows the ",
    "same pattern, fainter and noisier (fewer reads: isolated dark cells are lengths with few reads). Dashed lines: the start codon (0 to +2). The white diagonals at +1/+2 are the micrococcal nuclease ",
    "bias of A2. One library per fraction (n = 1). A read in two overlapping windows counts in both.")
save_figure(a2b, "A2b_metagene_clean_WT", 180, 150, a2b_caption)

# All samples: reads per million aligned reads (step 9, MAPQ filter), so that
# the mutants, with 6-16 times fewer aligned reads, are drawn on the same scale.
# 50 RPM is about 100 reads in the 30S wild type, the NAR cutoff of A2.
min_rpm   <- 50
rpm_break <- c(50, 100, 300, 1000, 3000)
aligned <- read_table("reports", "read_summary.tsv")[step == "4_aligned_mapq", .(sample, aligned = reads)]
ends <- merge(ends, aligned, by = "sample")
ends[, rpm := reads / aligned * 1e6]

a2_all <- a2_plot(ends, facet_grid(end + subunit ~ genotype,
                                   labeller = labeller(genotype = as_labeller(genotype_math, label_parsed))),
                  value = "rpm", cutoff = min_rpm, breaks = rpm_break, legend = "Reads per
million") +
    labs(title = "Footprint ends around start codons, all samples")
depths <- unique(ends[, .(sample, subunit, genotype, aligned)])
setorder(depths, subunit, genotype)
a2_all_caption <- paste0(
    "A2 (all samples). As A2, for the three genotypes (columns). Rows: 5' or 3' end, 30S or 70S fraction. ",
    "Colour: reads per million aligned reads of each library, log scale; cells below ", min_rpm, " RPM are not ",
    "drawn (about ", min_reads, " reads in the 30S wild type, the cutoff of the NAR). Aligned reads: ",
    paste0(depths$subunit, " ", genotype_labels[as.character(depths$genotype)], " ",
           format(depths$aligned, big.mark = ",", trim = TRUE), collapse = "; "),
    ". In the shallow libraries one cell above the cutoff holds few reads (", min_rpm, " RPM is ",
    round(min(depths$aligned) * min_rpm / 1e6), " reads in the smallest): their patterns are noisier.")
save_figure(a2_all, "A2_metagene_all_samples", 240, 240, a2_all_caption)

# ---- A3: initiator vs elongator tRNA in the 30S and 70S fractions (NAR Fig. 5A) ----
# Step 8 counts every read that aligns to a tRNA gene. Initiator: the four
# tRNA-fMet genes (metZ, metW, metV, metY; the GFF note says "initiator"),
# whose copies are identical, so they are summed. Elongator: every other tRNA.
# RPM: per million reads after trimming (step 7), the library size before any
# removal, as the counts come from the ncRNA step.
fraction_fill <- c(`30S` = "#5d6757", `70S` = "#b9c0ae")   # muted and light neutral of the palette

trna <- read_table("02_rrna", "ncrna_counts.tsv")[type == "tRNA"]
trna[, kind := fifelse(grepl("initiator", note), "initiator", "elongator")]
trimmed <- read_table("reports", "read_summary.tsv")[step == "2_trimmed", .(sample, trimmed = reads)]
a3 <- trna[, .(reads = sum(reads)), by = .(sample, subunit, genotype, kind)]
a3 <- merge(a3, trimmed, by = "sample")
a3[, rpm := reads / trimmed * 1e6]
a3[, genotype := as_genotype(genotype)]
a3[, kind := factor(kind, levels = c("initiator", "elongator"),
                    labels = c("Initiator tRNA (tRNA-fMet)", "Elongator tRNAs (all others)"))]

a3_plot <- ggplot(a3, aes(genotype, rpm, fill = subunit)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = palette_fp[["surface"]], linewidth = 0.5) +
    geom_text(aes(label = comma(rpm, accuracy = 1)), position = position_dodge(width = 0.75),
              vjust = -0.4, size = 2.5, colour = palette_fp[["fg"]], family = font_body) +
    facet_wrap(~ kind, scales = "free_y") +
    scale_x_discrete(labels = genotype_expr) +
    scale_fill_manual(values = fraction_fill, name = NULL, labels = c(`30S` = "30S fraction", `70S` = "70S fraction")) +
    scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Reads per million trimmed reads",
         title = "Initiator and elongator tRNA in the 30S and 70S fractions") +
    theme_fp() +
    theme(panel.grid.major.x = element_blank())

ratio <- dcast(a3[grepl("^Initiator", kind)], genotype ~ subunit, value.var = "rpm")
share <- a3[, .(share = reads[grepl("^Initiator", kind)] / sum(reads)), by = .(subunit, genotype)]
setorder(share, subunit, genotype)
setorder(ratio, genotype)
a3_caption <- paste0(
    "A3. Reads from initiator (tRNA-fMet: metZ, metW, metV, metY, summed because their copies are identical) ",
    "and elongator tRNAs (every other tRNA gene) in the 30S and 70S fractions, as in Sharma & Anand 2019, ",
    "Fig. 5A (drawn there as stacked bars). Reads counted in step 8 (Bowtie2 against the ncRNA set, one ",
    "alignment per read), in reads per million trimmed reads. 30S/70S ratio of initiator tRNA: ",
    paste0(genotype_labels[as.character(ratio$genotype)], " ", sprintf("%.2f", ratio$`30S` / ratio$`70S`),
           collapse = "; "),
    ". The 30S libraries of the mutants carry fewer reads of every tRNA (right panel), as most of their reads ",
    "are rRNA: as a share of all tRNA reads, initiator tRNA is ",
    paste0(share$subunit, " ", genotype_labels[as.character(share$genotype)], " ",
           percent(share$share, accuracy = 0.1), collapse = ", "),
    ", so the 30S/70S reversal of the NAR depends on the normalisation; the rise of initiator tRNA in the 70S ",
    "fraction of the mutants holds with both. One library per fraction and genotype (n = 1): no statistical test.")
save_figure(a3_plot, "A3_trna_initiator", 180, 85, a3_caption)

# ---- B: figures of the 30S-seq preprint (Jagodnik et al. 2025) adapted to these data ----
# 30S-seq has Free-30S, T-30S and 70S fractions with 3 replicates and RNA-seq;
# here one 30S and one 70S library per genotype. Regions as in 30S-seq: FarUTR
# (3' end at -20 or upstream), PreStart (3' end -19 to +2), Start (the read
# holds the whole start codon), ORF. Steps 14 (start windows) and 15 (sites).
fraction_labels <- c(`30S` = "30S fraction", `70S` = "70S fraction")
region_levels   <- c("FarUTR", "PreStart", "Start", "ORF")
region_fill     <- c(FarUTR = "#f3c3a5", PreStart = "#e09068", Start = "#8a7d3c", ORF = "#33401a")
aligned_all <- read_table("reports", "read_summary.tsv")[step == "4_aligned_mapq", .(sample, aligned = reads)]

# ---- B1: where the reads go (30S-seq Fig. 1c) ----
# Left: every trimmed read, by what it aligned to in step 8 (ncRNA set) or 9
# (genome, MAPQ >= 10). Right: the genome reads inside the start-codon windows
# of step 14 (-400 to +100), by region. The windows cover the first 100 nt of
# each ORF only, so ORF is not the share of the whole coding sequence.
steps <- dcast(read_table("reports", "read_summary.tsv"), sample ~ step, value.var = "reads")
ncrna <- read_table("02_rrna", "ncrna_counts.tsv")
ncrna[, kind := fifelse(type %in% c("rRNA", "tRNA"), type, "other ncRNA")]
fate <- ncrna[, .(reads = sum(reads)), by = .(sample, subunit, genotype, kind)]
fate <- rbind(fate,
              merge(unique(ncrna[, .(sample, subunit, genotype)]), steps, by = "sample")[,
                  .(sample, subunit, genotype,
                    kind  = rep(c("genome (MAPQ >= 10)", "not kept"), each = .N),
                    reads = c(`4_aligned_mapq`, `3_not_rrna` - `4_aligned_mapq`))])
fate[, share := reads / sum(reads), by = sample]
fate_levels <- c("rRNA", "tRNA", "other ncRNA", "not kept", "genome (MAPQ >= 10)")
fate_fill   <- c(rRNA = "#7a7f86", tRNA = "#b9c0ae", `other ncRNA` = "#d8ddcd", `not kept` = "#f1f2ee",
                 `genome (MAPQ >= 10)` = "#4a5a22")
fate[, kind := factor(kind, levels = fate_levels)]

regions <- read_table("07_start_windows", "gene_regions.tsv")
regions <- melt(regions, id.vars = c("sample", "subunit", "genotype", "locus_tag", "gene"),
                measure.vars = region_levels, variable.name = "kind", value.name = "reads")
regions <- regions[, .(reads = sum(reads)), by = .(sample, subunit, genotype, kind)]
regions[, share := reads / sum(reads), by = sample]
regions[, kind := factor(kind, levels = region_levels)]

b1_data <- rbind(fate[, panel := "All trimmed reads"], regions[, panel := "Genome reads in the start windows"])
b1_data[, panel := factor(panel, levels = c("All trimmed reads", "Genome reads in the start windows"))]
b1_data[, genotype := as_genotype(genotype)]
b1_data[, kind := factor(kind, levels = c(fate_levels, region_levels))]
b1_data[, lab := fifelse(share >= 0.06, percent(share, accuracy = 1), "")]
b1_data[, lab_colour := fifelse(kind %in% c("genome (MAPQ >= 10)", "Start", "ORF", "rRNA"), "light", "dark")]

b1 <- ggplot(b1_data, aes(x = genotype, y = share, fill = kind)) +
    geom_col(width = 0.75, colour = palette_fp[["surface"]], linewidth = 0.3,
             position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = lab, colour = lab_colour, group = kind), position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 2.3, family = font_body) +
    facet_grid(subunit ~ panel, labeller = labeller(subunit = fraction_labels)) +
    coord_flip() +
    scale_x_discrete(labels = genotype_expr, limits = rev) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(0)) +
    scale_fill_manual(values = c(fate_fill, region_fill), name = NULL, drop = TRUE) +
    scale_colour_manual(values = c(light = "#ffffff", dark = palette_fp[["fg"]]), guide = "none") +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = NULL, y = "Share of reads", title = "Where the reads of each library go") +
    theme_fp() +
    theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(6, "mm"))

rrna_share <- fate[kind == "rRNA"][order(subunit, genotype)]
b1_caption <- paste0(
    "B1. Reads of each library, adapted from Jagodnik et al. 2025 (30S-seq), Fig. 1c. Left: every read after ",
    "trimming, by what it aligned to: the ncRNA set of step 8 (rRNA, tRNA, other ncRNA and tmRNA, one alignment ",
    "per read), the genome with MAPQ >= 10 (step 9), or neither (not kept: unaligned, multimapped or shorter ",
    "than 12 nt). rRNA: ", paste0(rrna_share$subunit, " ", genotype_labels[as.character(rrna_share$genotype)], " ",
                                   percent(rrna_share$share, accuracy = 1), collapse = ", "),
    ". Right: the genome reads that fall in the windows around annotated start codons (step 14, -400 to +100 ",
    "nt), by the regions of 30S-seq: FarUTR (3' end at -20 or upstream), PreStart (3' end from -19 to +2), Start ",
    "(the read holds the whole start codon), ORF. The windows reach only 100 nt into each ORF, so ORF here is ",
    "not the share of whole coding sequences, and the upstream part also holds reads of upstream genes. ",
    "30S-seq split the 30S into Free and translating (T) fractions; here there is one 30S fraction. One library ",
    "per fraction and genotype (n = 1). Shares below 6 % are not labelled.")
save_figure(b1, "B1_read_fates", 180, 95, b1_caption)

# ---- B2: gene profiles, 30S over 70S (30S-seq Fig. 1d, e; 3d, g; 4c, f) ----
# Coverage of each gene's start window from the per-read table of step 14:
# every read covers its bases from 5' to 3' end. Reads per million aligned reads.
b2_genes <- c("sodB", "tisB", "focA", "skp", "alx", "ucpA")
b2_from  <- -250
reads_file <- function(s) file.path(results, "07_start_windows", "per_sample", paste0(s, ".reads_at_starts.tsv.gz"))
# Per-read tables of step 14, read once (B2, B3). gzfile(): fread needs R.utils to read .gz
reads_cache <- new.env()
get_reads <- function(s) {
    if (!exists(s, envir = reads_cache)) {
        assign(s, as.data.table(read.delim(gzfile(reads_file(s)), stringsAsFactors = FALSE)), envir = reads_cache)
    }
    get(s, envir = reads_cache)
}
b2_samples <- c("30S_WT", "70S_WT")
if (!all(file.exists(reads_file(b2_samples)))) {
    message("B2 skipped: no 07_start_windows/per_sample/*.reads_at_starts.tsv.gz")
} else {
    cover <- rbindlist(lapply(b2_samples, function(s) {
        r <- get_reads(s)[gene %in% b2_genes]
        r[, i := .I]
        pos <- r[, .(pos = seq(end5, end3)), by = .(gene, i)]
        pos[, .(reads = .N), by = .(gene, pos)][, sample := s]
    }))
    cover <- merge(cover, aligned_all, by = "sample")
    cover[, rpm := reads / aligned * 1e6]
    cover[, subunit := sub("_.*", "", sample)]
    # every position from b2_from to +100 drawn, zero where no read covers it
    grid <- CJ(gene = b2_genes, pos = b2_from:100, subunit = c("30S", "70S"))
    cover <- merge(grid, cover[pos >= b2_from & pos <= 100, .(gene, pos, subunit, rpm)],
                   by = c("gene", "pos", "subunit"), all.x = TRUE)
    cover[is.na(rpm), rpm := 0]
    cover[, gene := factor(gene, levels = b2_genes)]

    tss <- read_table("08_urbs", "gene_tss.tsv")[gene %in% b2_genes, .(gene, tss = -utr_length)]
    tss[, gene := factor(gene, levels = b2_genes)]
    tss_shown <- tss[tss >= b2_from]
    sites <- fread(file.path(results, "08_urbs", "urbs_sites.tsv"), sep = "\t")[genotype == "WT" & gene %in% b2_genes]
    sites <- sites[uRBS == "yes"]
    sites[, class := fifelse(uRBS_fdr == "yes", "uRBS_fdr", "uRBS (rule only)")]
    sites[, gene := factor(gene, levels = b2_genes)]
    subunit_colour <- c(`30S` = "#4a5a22", `70S` = "#7a7f86")

    b2 <- ggplot(cover, aes(pos, rpm)) +
        annotate("rect", xmin = 0, xmax = 100, ymin = -Inf, ymax = Inf, fill = palette_fp[["soft"]], alpha = 0.6) +
        geom_rect(data = sites, aes(xmin = site_start, xmax = site_end, ymin = -Inf, ymax = Inf),
                  inherit.aes = FALSE, fill = "#e09068", alpha = 0.25) +
        geom_area(data = cover[subunit == "70S"], fill = subunit_colour[["70S"]], alpha = 0.35) +
        geom_line(aes(colour = subunit), linewidth = 0.4) +
        geom_vline(data = tss_shown, aes(xintercept = tss), colour = palette_fp[["fg"]], linewidth = 0.3,
                   linetype = "22") +
        geom_text(data = tss_shown, aes(x = tss, y = Inf, label = "TSS"), inherit.aes = FALSE, vjust = 1.3,
                  hjust = -0.1, size = 2.3, colour = palette_fp[["fg"]], family = font_body) +
        facet_wrap(~ gene, ncol = 2, scales = "free_y",
                   labeller = as_labeller(function(x) x)) +
        scale_colour_manual(values = subunit_colour, labels = fraction_labels, name = NULL) +
        scale_x_continuous(breaks = seq(b2_from, 100, 50), expand = expansion(0)) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
        labs(x = "Position relative to the start codon (nt)", y = "Coverage (reads per million aligned)",
             title = "Footprint coverage along named genes, wild type") +
        theme_fp() +
        theme(strip.text = element_text(face = "italic"), panel.spacing = unit(4, "mm"))

    nreads <- cover[subunit == "30S", .(peak = max(rpm)), by = gene]
    no_tss <- setdiff(b2_genes, as.character(tss$gene))
    far    <- tss[tss < b2_from]
    b2_caption <- paste0(
        "B2. Coverage of the wild-type 30S (olive line) and 70S (grey, filled) footprints around the start codon of ",
        "genes shown in Jagodnik et al. 2025 (30S-seq), Figs. 1d-e, 3d, 3g, 4c, 4f. Each read covers its bases from ",
        "its 5' to its 3' end (per-read table of step 14), in reads per million aligned reads of its library. ",
        "Shaded olive: the first 100 nt of the ORF; shaded rust: uRBS called in step 15 (rule, with or without the ",
        "FDR); dashed line: the confirmed RegulonDB TSS used in step 15",
        if (length(no_tss)) paste0(" (none for ", paste(no_tss, collapse = ", "), ")") else "",
        if (nrow(far)) paste0("; TSS upstream of the axis: ", paste0(far$gene, " ", far$tss, collapse = ", ")) else "",
        ". 30S-seq draws the mean of 3 replicates with a min-max band; here one library per fraction (n = 1), so ",
        "no band. Peak 30S coverage: ", paste0(nreads$gene, " ", sprintf("%.0f", nreads$peak), collapse = ", "),
        " RPM: tisB and focA have few reads in these data.")
    save_figure(b2, "B2_gene_profiles_WT", 180, 150, b2_caption)
}

# ---- B3: global footprint around the start codon (30S-seq Fig. 1f) ----
# First genes of operons: genes that are the first gene of at least one
# RegulonDB transcription unit and lie inside no other unit of the same strand
# (so that their 5'UTR is not the end of an upstream gene). Genes with at
# least b3_min_tir 30S reads at the TIR (PreStart + Start) of their genotype.
# Each gene's coverage is scaled to sum 1 over the window, then averaged:
# every gene weighs the same.
b3_min_tir <- 15
b3_range   <- c(-100, 100)
tu_file    <- if (length(args) >= 3) args[3] else ""
all_samples <- unique(read_table("07_start_windows", "gene_regions.tsv")$sample)
if (tu_file == "" || !file.exists(tu_file) || !all(file.exists(reads_file(all_samples)))) {
    message("B3 skipped: give the RegulonDB TUSet.gff3 as third argument (and the per-read tables of step 14)")
} else {
    tu <- fread(tu_file, sep = "\t", header = FALSE)[grepl("FirstGene=", V9)]
    tu[, first := sub("\\(.*", "", sub(".*FirstGene=", "", V9))]
    bed <- fread(file.path(results, "07_start_windows", "start_windows.bed"), sep = "\t", header = FALSE,
                 col.names = c("chrom", "from", "to", "gene", "start0", "strand", "locus_tag"))
    bed[, start := start0 + 1]
    # a gene is internal when its start codon lies in a unit of its strand that it does not lead
    inside <- tu[bed, on = .(V7 = strand), allow.cartesian = TRUE, nomatch = 0L,
                 .(gene = i.gene, internal = i.start >= x.V4 & i.start <= x.V5 & i.gene != x.first)]
    internal  <- unique(inside[internal == TRUE, gene])
    first_ops <- intersect(setdiff(unique(tu$first), internal), bed$gene)

    gr  <- read_table("07_start_windows", "gene_regions.tsv")
    tir <- gr[subunit == "30S" & gene %in% first_ops & PreStart + Start >= b3_min_tir, .(genotype, gene)]
    b3 <- rbindlist(lapply(all_samples, function(s) {
        geno  <- unique(gr[sample == s, genotype])
        genes <- tir[genotype == geno, gene]
        r <- get_reads(s)[gene %in% genes & end3 >= b3_range[1] & end5 <= b3_range[2]]
        r[, `:=`(a = pmax(end5, b3_range[1]), b = pmin(end3, b3_range[2]))]
        # coverage by difference: +1 at the 5' end, -1 one past the 3' end
        ev <- rbind(r[, .(gene, pos = a, d = 1L)], r[, .(gene, pos = b + 1L, d = -1L)])
        ev <- ev[, .(d = sum(d)), by = .(gene, pos)]
        grid <- CJ(gene = genes, pos = b3_range[1]:(b3_range[2] + 1))
        cov <- merge(grid, ev, by = c("gene", "pos"), all.x = TRUE)
        cov[is.na(d), d := 0L]
        setorder(cov, gene, pos)
        cov[, depth := cumsum(d), by = gene]
        cov <- cov[pos <= b3_range[2]]
        cov[, share := depth / sum(depth), by = gene]
        cov <- cov[is.finite(share)]
        cov[, .(share = mean(share)), by = pos][, sample := s]
    }))
    b3 <- merge(b3, unique(gr[, .(sample, subunit, genotype)]), by = "sample")
    b3[, genotype := as_genotype(genotype)]
    b3_plot <- ggplot(b3, aes(pos, share, colour = genotype, linetype = genotype)) +
        annotate("rect", xmin = 0, xmax = b3_range[2], ymin = -Inf, ymax = Inf, fill = palette_fp[["soft"]],
                 alpha = 0.5) +
        geom_vline(xintercept = -19.5, colour = palette_fp[["muted"]], linewidth = 0.25, linetype = "13") +
        geom_line(linewidth = 0.5) +
        facet_wrap(~ subunit, ncol = 1, scales = "free_y", labeller = as_labeller(fraction_labels)) +
        scale_colour_manual(values = genotype_colour, labels = genotype_expr, name = NULL) +
        scale_linetype_manual(values = genotype_line, labels = genotype_expr, name = NULL) +
        scale_x_continuous(breaks = seq(b3_range[1], b3_range[2], 20), expand = expansion(mult = 0.02)) +
        scale_y_continuous(labels = percent_format(accuracy = 0.1), expand = expansion(mult = c(0, 0.05))) +
        labs(x = "Position relative to the start codon (nt)", y = "Mean coverage (% of each gene's window)",
             title = "Footprint coverage around the start codon of first genes of operons") +
        theme_fp()
    tu_src  <- file.path(dirname(tu_file), "tu_source.txt")
    tu_when <- if (file.exists(tu_src)) sub("^downloaded *: *", "", grep("^downloaded", readLines(tu_src), value = TRUE)) else "date unknown"
    ng <- tir[, .N, by = genotype][order(match(genotype, genotype_levels))]
    b3_caption <- paste0(
        "B3. Mean footprint coverage around the start codon of the first genes of operons, adapted from ",
        "Jagodnik et al. 2025 (30S-seq), Fig. 1f. First genes of operons: genes that lead at least one ",
        "RegulonDB transcription unit (TUSet.gff3, downloaded ", tu_when, ") and lie inside no other unit of the ",
        "same strand: ", length(first_ops), " genes with a start window. Of these, the genes with at least ",
        b3_min_tir, " 30S reads at the translation initiation region (PreStart + Start, step 14) in each genotype: ",
        paste0(genotype_labels[ng$genotype], " ", ng$N, collapse = ", "),
        "; the 70S line of each genotype uses the same genes. Each read covers its bases from 5' to 3' end; each ",
        "gene's coverage is scaled to sum 1 over ", b3_range[1], " to +", b3_range[2], " nt and the genes are ",
        "averaged, so every gene weighs the same. Shaded: the ORF; dotted line: the FarUTR / PreStart boundary ",
        "for 3' ends (-20). The genes are chosen by their reads at the TIR, so part of the peak there comes from ",
        "the selection, as in 30S-seq; in the shallow mutant libraries only genes with many TIR reads pass, which ",
        "raises their peak: compare the shapes, not the heights. 30S-seq used EcoCyc operons and the T-30S fraction; here RegulonDB and the whole 30S ",
        "fraction, one library per fraction and genotype (n = 1).")
    save_figure(b3_plot, "B3_global_footprint", 160, 120, b3_caption)
}

# ---- B4: 2D map of footprint 5' and 3' ends (30S-seq Fig. 2) ----
# Reads per (5' end, 3' end) offset from step 14, in reads per million aligned.
b4_x <- c(-80, 20)    # 5' end
b4_y <- c(-40, 60)    # 3' end
b4_min_rpm <- 5
ends2d <- read_table("07_start_windows", "ends_2d.tsv")
ends2d <- merge(ends2d, aligned_all, by = "sample")
ends2d[, rpm := reads / aligned * 1e6]
ends2d[, genotype := as_genotype(genotype)]
b4_in <- ends2d[end5 >= b4_x[1] & end5 <= b4_x[2] & end3 >= b4_y[1] & end3 <= b4_y[2]]
lengths_iso <- data.table(len = c(14, 30, 40))   # end3 = end5 + len - 1
b4 <- ggplot(b4_in[rpm >= b4_min_rpm], aes(end5, end3)) +
    geom_tile(aes(fill = rpm), width = 1, height = 1) +
    geom_abline(data = lengths_iso, aes(intercept = len - 1, slope = 1), colour = palette_fp[["muted"]],
                linewidth = 0.25, linetype = "13") +
    geom_hline(yintercept = c(-0.5, 2.5), colour = palette_fp[["fg"]], linewidth = 0.2, linetype = "22") +
    geom_vline(xintercept = c(-0.5, 2.5), colour = palette_fp[["fg"]], linewidth = 0.2, linetype = "22") +
    facet_grid(subunit ~ genotype, labeller = labeller(subunit = fraction_labels,
                                                       genotype = as_labeller(genotype_math, label_parsed))) +
    scale_fill_gradientn(colours = ramp, trans = "log10", labels = label_comma(), name = "Reads per\nmillion",
                         breaks = c(5, 20, 100, 500)) +
    guides(fill = guide_colourbar(barheight = unit(40, "mm"), barwidth = unit(3, "mm"))) +
    scale_x_continuous(breaks = seq(b4_x[1], b4_x[2], 20), limits = b4_x + c(-0.5, 0.5), expand = expansion(0)) +
    scale_y_continuous(breaks = seq(b4_y[1], b4_y[2], 20), limits = b4_y + c(-0.5, 0.5), expand = expansion(0)) +
    coord_fixed() +
    labs(x = "5' end relative to the start codon (nt)", y = "3' end relative to the start codon (nt)",
         title = "5' and 3' ends of each footprint around start codons") +
    theme_fp() +
    theme(legend.position = "right", panel.grid.major = element_blank(), panel.spacing = unit(4, "mm"),
          panel.background = element_rect(fill = palette_fp[["surface"]], colour = palette_fp[["line"]]))
b4_share <- ends2d[, .(share = sum(reads[end5 >= b4_x[1] & end5 <= b4_x[2] & end3 >= b4_y[1] & end3 <= b4_y[2]]) /
                       sum(reads)), by = .(subunit, genotype)][order(subunit, genotype)]
b4_caption <- paste0(
    "B4. Each footprint placed by its 5' end (x) and its 3' end (y) relative to the first base of the annotated ",
    "start codon, adapted from Jagodnik et al. 2025 (30S-seq), Fig. 2; one panel per fraction and genotype. Reads ",
    "summed over every start window of step 14, in reads per million aligned reads; cells below ", b4_min_rpm,
    " RPM are not drawn. Dashed lines: the start codon (0 to +2) on each axis; dotted diagonals: footprints of 14, ",
    "30 and 40 nt. A 30S on the start codon gives a short footprint whose 3' end stops a few nt past the AUG; ",
    "reads with the 5' end far upstream and the 3' end near the start are long 30S footprints covering the ",
    "5'UTR. Share of window reads inside the axes: ",
    paste0(b4_share$subunit, " ", genotype_labels[as.character(b4_share$genotype)], " ",
           percent(b4_share$share, accuracy = 1), collapse = ", "),
    ". As in 30S-seq and A2, micrococcal nuclease cuts rarely 5' of G, so few ends fall at +2 (the G of AUG). ",
    "One library per fraction and genotype (n = 1); the 1D projections are in B4_projections.")
save_figure(b4, "B4_ends_2d", 180, 135, b4_caption)

# 1D projections: reads by 5' end and by 3' end, as a share of each library's window reads
proj <- rbind(
    ends2d[, .(reads = sum(reads)), by = .(sample, subunit, genotype, pos = end5)][, end := "5' end"],
    ends2d[, .(reads = sum(reads)), by = .(sample, subunit, genotype, pos = end3)][, end := "3' end"])
proj[, share := reads / sum(reads), by = .(sample, end)]
proj[, end := factor(end, levels = c("5' end", "3' end"))]
b4p <- ggplot(proj[pos >= -80 & pos <= 60], aes(pos, share, colour = genotype, linetype = genotype)) +
    geom_vline(xintercept = c(-0.5, 2.5), colour = palette_fp[["fg"]], linewidth = 0.2, linetype = "22") +
    geom_line(linewidth = 0.45) +
    facet_grid(subunit ~ end, labeller = labeller(subunit = fraction_labels), scales = "free_y") +
    scale_colour_manual(values = genotype_colour, labels = genotype_expr, name = NULL) +
    scale_linetype_manual(values = genotype_line, labels = genotype_expr, name = NULL) +
    scale_x_continuous(breaks = seq(-80, 60, 20), expand = expansion(0)) +
    scale_y_continuous(labels = percent_format(accuracy = 0.1), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Position relative to the start codon (nt)", y = "Reads (% of the window reads of the library)",
         title = "Footprint ends around start codons, one end at a time") +
    theme_fp() +
    theme(panel.spacing.x = unit(6, "mm"))
b4p_caption <- paste0(
    "B4 (projections). The map of B4 summed along each axis: reads by the position of their 5' end (left) and ",
    "of their 3' end (right), as a share of all reads of the library in the start windows of step 14 (-400 to ",
    "+100), drawn from -80 to +60. Dashed lines: the start codon. The mutants are drawn as shares because their ",
    "libraries are 6-16 times smaller. One library per fraction and genotype (n = 1).")
save_figure(b4p, "B4_projections", 180, 110, b4p_caption)

# ---- B5: sites with 30S/70S >= 5 per region (30S-seq Ext. Data Fig. 7) ----
# FarUTR and PreStart: the sites of step 15 with 30S/70S >= 5 and >= 10 30S
# reads (the thresholds of the rule, without the comparison with Start).
# Start: the start codon of each tested gene, same ratio and pseudocount.
sites_all <- read_table("08_urbs", "urbs_sites.tsv")
tested    <- read_table("08_urbs", "tested_genes.tsv")
gr <- read_table("07_start_windows", "gene_regions.tsv")
lib <- merge(unique(gr[, .(sample, subunit, genotype)]), aligned_all, by = "sample")
start70 <- gr[subunit == "70S", .(genotype, locus_tag, start_70S = Start)]
st <- merge(tested, start70, by = c("genotype", "locus_tag"), all.x = TRUE)
st[is.na(start_70S), start_70S := 0]
st <- merge(st, dcast(lib, genotype ~ subunit, value.var = "aligned"), by = "genotype")
st[, ratio := ((start_30S + 1) / `30S`) / ((start_70S + 1) / `70S`)]
b5 <- rbind(
    sites_all[ratio_30S_70S >= 5 & reads_30S >= 10, .(n = .N), by = .(genotype, region)],
    st[ratio >= 5, .(n = .N, region = "Start"), by = genotype])
b5 <- merge(CJ(genotype = genotype_levels, region = c("FarUTR", "PreStart", "Start")), b5,
            by = c("genotype", "region"), all.x = TRUE)
b5[is.na(n), n := 0L]
b5[, genotype := as_genotype(genotype)]
b5[, region := factor(region, levels = c("FarUTR", "PreStart", "Start"))]
b5_plot <- ggplot(b5, aes(region, n, fill = region)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = n), vjust = -0.4, size = 2.6, colour = palette_fp[["fg"]], family = font_body) +
    facet_wrap(~ genotype, labeller = as_labeller(genotype_math, label_parsed)) +
    scale_fill_manual(values = region_fill, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Sites with 30S/70S >= 5", title = "30S-enriched sites by region") +
    theme_fp() +
    theme(panel.grid.major.x = element_blank())
ntested <- tested[, .N, by = genotype][order(match(genotype, genotype_levels))]
b5_caption <- paste0(
    "B5. Number of sites with 30S/70S >= 5, by region, adapted from Jagodnik et al. 2025 (30S-seq), Extended ",
    "Data Fig. 7. FarUTR and PreStart: the sites of step 15 (peaks of 30S coverage in the 5'UTR) with 30S/70S >= 5 ",
    "and at least 10 30S reads, the thresholds of the uRBS rule without its comparison with the Start reads. ",
    "Start: the start codon of each tested gene with 30S/70S >= 5. Ratios in reads per million aligned reads, ",
    "pseudocount 1, as in step 15. Only genes tested in step 15 (>= 10 30S reads on the start codon): ",
    paste0(genotype_labels[ntested$genotype], " ", ntested$N, collapse = ", "),
    " genes, so the counts of the mutants mostly reflect their depth (B5 is not normalised; see the rarefaction ",
    "of step 15b). 30S-seq used the T-30S/70S ratio; here the whole 30S fraction. n = 1 per fraction and genotype.")
save_figure(b5_plot, "B5_enriched_sites", 150, 75, b5_caption)

# ---- B6: uRBS ranking and positions (30S-seq Figs. 3e, f; 4a), wild type ----
wt_sites <- sites_all[genotype == "WT"]
wt_sites[, class := fifelse(uRBS_fdr == "yes", "uRBS_fdr", fifelse(uRBS == "yes", "uRBS", "site"))]
wt_sites[, class := factor(class, levels = c("site", "uRBS", "uRBS_fdr"))]
b6_colour <- c(site = "#b9c0ae", uRBS = "#e09068", uRBS_fdr = "#4a5a22")
b6_labels <- c(site = "Other sites", uRBS = "uRBS (rule only)", uRBS_fdr = "uRBS_fdr")
setorder(wt_sites, region, -ratio_30S_70S)
wt_sites[, rank := seq_len(.N), by = region]
# labels: the uRBS_fdr with the highest site/Start ratio, 6 per region; labels that would overlap are dropped
top <- wt_sites[class == "uRBS_fdr"][order(-ratio_site_start)][, head(.SD, 6), by = region]
b6a <- ggplot(wt_sites, aes(rank, ratio_30S_70S)) +
    geom_hline(yintercept = 5, colour = palette_fp[["muted"]], linewidth = 0.3, linetype = "22") +
    geom_point(aes(colour = class, size = class), alpha = 0.85) +
    geom_text(data = top, aes(label = gene), angle = 90, hjust = -0.25, size = 2.2, fontface = "italic",
              colour = palette_fp[["fg"]], family = font_body, check_overlap = TRUE) +
    facet_wrap(~ region, labeller = as_labeller(c(FarUTR = "FarUTR (3' end at -20 or upstream)",
                                                  PreStart = "PreStart (3' end -19 to +2)")), scales = "free_x") +
    scale_colour_manual(values = b6_colour, labels = b6_labels, name = NULL) +
    scale_size_manual(values = c(site = 0.5, uRBS = 1.1, uRBS_fdr = 1.4), guide = "none") +
    scale_y_log10(labels = label_comma(), expand = expansion(mult = c(0.03, 0.2))) +
    labs(x = "Sites ranked by 30S/70S within the region", y = "30S/70S (reads per million, log scale)",
         title = "Upstream sites ranked by 30S enrichment, wild type") +
    theme_fp()
b6a_caption <- paste0(
    "B6. Every site of step 15 in the wild type (peaks of 30S coverage in the 5'UTR of the ", nrow(tested[genotype == "WT"]),
    " genes tested), ranked by 30S/70S in reads per million aligned reads (pseudocount 1), adapted from Jagodnik et ",
    "al. 2025 (30S-seq), Figs. 3e-f. Dashed line: the ratio of 5 of the uRBS rule; the rule also needs >= 10 30S ",
    "reads and 30S >= Start of the same mRNA, so some sites above the line are not uRBS. uRBS_fdr: uRBS that pass ",
    "the empirical FDR of step 15 (per-gene permutations of the upstream reads, q <= 0.05). Labels: up to 6 ",
    "uRBS_fdr per region with the highest site/Start ratio (",
    paste0(top$gene, collapse = ", "), "; labels that would overlap are not drawn). Sites: ",
    paste0(b6_labels[levels(wt_sites$class)], " ", as.integer(table(wt_sites$class)), collapse = ", "),
    ". 30S-seq ranks by T-30S/70S normalised to RNA-seq; there is no RNA-seq here, and n = 1.")
save_figure(b6a, "B6_ranking_WT", 180, 95, b6a_caption)

urbs_pos <- sites_all[uRBS == "yes"]
urbs_pos[, class := factor(fifelse(uRBS_fdr == "yes", "uRBS_fdr", "uRBS"), levels = c("uRBS", "uRBS_fdr"))]
urbs_pos[, genotype := as_genotype(genotype)]
b6b <- ggplot(urbs_pos, aes(site_end, fill = class)) +
    geom_vline(xintercept = -19.5, colour = palette_fp[["muted"]], linewidth = 0.3, linetype = "22") +
    geom_histogram(binwidth = 10, boundary = 0.5, colour = palette_fp[["surface"]], linewidth = 0.2) +
    facet_wrap(~ genotype, ncol = 1, scales = "free_y", labeller = as_labeller(genotype_math, label_parsed)) +
    scale_fill_manual(values = b6_colour, labels = b6_labels, name = NULL) +
    scale_x_continuous(breaks = seq(-400, 0, 50)) +
    scale_y_continuous(breaks = function(l) unique(floor(pretty(l))), expand = expansion(mult = c(0, 0.1))) +
    labs(x = "3' end of the uRBS relative to the start codon (nt)", y = "uRBS",
         title = "Where the uRBS sit") +
    theme_fp()
pos_n <- urbs_pos[, .(n = .N, far = sum(region == "FarUTR"), med = as.numeric(median(site_end))), by = genotype][order(genotype)]
b6b_caption <- paste0(
    "B6 (positions). 3' end of each uRBS (step 15) relative to the first base of the start codon, in bins of 10 ",
    "nt, adapted from Jagodnik et al. 2025 (30S-seq), Fig. 4a. Dashed line: the FarUTR / PreStart boundary ",
    "(3' end at -20). uRBS per genotype (FarUTR of them): ",
    paste0(genotype_labels[as.character(pos_n$genotype)], " ", pos_n$n, " (", pos_n$far, ")", collapse = ", "),
    ". How far upstream a uRBS can be found depends on the 5'UTR length, taken from the farthest confirmed ",
    "RegulonDB TSS (at most 400 nt). n = 1 per fraction and genotype.")
save_figure(b6b, "B6_positions", 150, 120, b6b_caption)

# ---- SD-like motifs, classes of 30S-seq (Fig. 4i, j legend) ----
# Number of nucleotides matching the SD consensus (AGGAGGU: the complement of
# the 3' end of the 16S rRNA, ...ACCUCCU-3'), where a G in place of a
# consensus A counts as a match with a mismatch (G-U pair with the 16S).
# Score = matching nt, minus 1 when there is any A-to-G mismatch:
# weak 3 (3 nt, or 4 with A-to-G), mild 4 (4, or 5 with A-to-G), strong >= 5.
sd_consensus <- "AGGAGGU"
sd_parts <- unique(unlist(lapply(3:7, function(len) {
    vapply(seq_len(nchar(sd_consensus) - len + 1), function(i) substr(sd_consensus, i, i + len - 1), "")
})))
sd_best <- function(seqs) {
    seqs  <- toupper(gsub("T", "U", seqs))
    score <- rep(0L, length(seqs)); type <- rep("none", length(seqs))
    for (part in sd_parts) {
        len <- nchar(part)
        exact   <- grepl(part, seqs, fixed = TRUE)
        relaxed <- grepl(gsub("A", "[AG]", part, fixed = TRUE), seqs)
        sc <- ifelse(exact, len, ifelse(relaxed, len - 1L, 0L))
        lab <- ifelse(exact, as.character(len), paste0(len, "G"))
        better <- sc > score | (sc == score & sc > 0 & exact & grepl("G$", type))
        score[better] <- sc[better]; type[better] <- lab[better]
    }
    cls <- ifelse(score >= 5, "strong", ifelse(score == 4, "mild", ifelse(score == 3, "weak", "none")))
    list(class = cls, type = ifelse(score >= 3, type, "none"))
}
sd_levels <- c("none", "weak", "mild", "strong")
sd_fill   <- c(none = "#eef0e8", weak = "#d8ddcd", mild = "#b8804a", strong = "#4a5a22")

# ---- B7: SD-like motifs in the uRBS against background (30S-seq Fig. 4i, j), wild type ----
usd_file <- file.path(results, "09_usd", "usd_sites.tsv")
if (!file.exists(usd_file)) {
    message("B7 skipped: no 09_usd/usd_sites.tsv (step 16)")
} else {
    usd <- fread(usd_file, sep = "\t")[genotype == "WT"]
    sd  <- sd_best(usd$sequence)
    usd[, `:=`(sd = factor(sd$class, levels = sd_levels), sd_type = sd$type)]
    # groups: background, other sites, every uRBS by the rule, and the uRBS_fdr among them
    groups <- rbind(usd[class == "background"][, group := "Background"],
                    usd[class == "site"][, group := "Other sites"],
                    usd[class %in% c("uRBS", "uRBS_fdr")][, group := "uRBS (rule)"],
                    usd[class == "uRBS_fdr"][, group := "uRBS_fdr"])
    group_levels <- c("Background", "Other sites", "uRBS (rule)", "uRBS_fdr")
    groups[, group := factor(group, levels = group_levels)]
    b7 <- groups[, .N, by = .(region, group, sd)]
    b7[, share := N / sum(N), by = .(region, group)]
    b7n <- groups[, .N, by = .(region, group)]
    # hypergeometric test, each group against the background of its region: population =
    # group + background; successes = windows of the class
    hyper <- rbindlist(lapply(c("FarUTR", "PreStart"), function(r) {
        bg <- groups[region == r & group == "Background"]
        rbindlist(lapply(c("uRBS (rule)", "uRBS_fdr"), function(g) {
            x <- groups[region == r & group == g]
            rbindlist(lapply(c("mild", "strong"), function(cl) {
                k <- sum(x$sd == cl); n <- nrow(x); K <- k + sum(bg$sd == cl); N <- n + nrow(bg)
                data.table(region = r, group = g, sd = cl, k = k, n = n,
                           fold = (k / n) / (sum(bg$sd == cl) / nrow(bg)),
                           p = phyper(k - 1, K, N - K, n, lower.tail = FALSE))
            }))
        }))
    }))
    b7_plot <- ggplot(b7, aes(group, share, fill = sd)) +
        geom_col(width = 0.7, colour = palette_fp[["surface"]], linewidth = 0.3,
                 position = position_stack(reverse = TRUE)) +
        geom_text(data = b7n, aes(group, 1, label = paste0("n = ", N)), inherit.aes = FALSE, vjust = -0.5,
                  size = 2.3, colour = palette_fp[["muted"]], family = font_body) +
        facet_wrap(~ region, labeller = as_labeller(c(FarUTR = "FarUTR (3' end at -20 or upstream)",
                                                      PreStart = "PreStart (3' end -19 to +2)"))) +
        scale_fill_manual(values = sd_fill, name = "Best SD-like motif",
                          labels = c(none = "none", weak = "weak", mild = "mild", strong = "strong")) +
        scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
        labs(x = NULL, y = "Windows", title = "SD-like motifs in the upstream 30S binding sites, wild type") +
        theme_fp() +
        theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))
    hf <- function(r, g, cl) {
        h <- hyper[region == r & group == g & sd == cl]
        paste0(h$k, "/", h$n, ", ", sprintf("%.1f", h$fold), "-fold, p = ", signif(h$p, 2))
    }
    b7_caption <- paste0(
        "B7. Best SD-like motif in each window of step 16 in the wild type, in the classes of Jagodnik et al. ",
        "2025 (30S-seq), Fig. 4i: matches to the SD consensus AGGAGGU (the complement of the 3' end of the 16S ",
        "rRNA; the preprint does not give its consensus), where a G in place of a consensus A counts with an ",
        "A-to-G mismatch. Weak: 3 nt, or 4 with an A-to-G mismatch; mild: 4 nt, or 5 with a mismatch; strong: 5 ",
        "to 7 nt (6 or 7 with a mismatch). Background: windows of the same length and region drawn from the tested ",
        "5' regions (10 per site, seed 1 of step 16); uRBS (rule) includes the uRBS_fdr. Hypergeometric test ",
        "against the background (population = group + background), FarUTR: uRBS (rule) mild ",
        hf("FarUTR", "uRBS (rule)", "mild"), ", strong ", hf("FarUTR", "uRBS (rule)", "strong"), "; uRBS_fdr mild ",
        hf("FarUTR", "uRBS_fdr", "mild"), ", strong ", hf("FarUTR", "uRBS_fdr", "strong"), ". PreStart: uRBS (rule) ",
        "strong ", hf("PreStart", "uRBS (rule)", "strong"), "; uRBS_fdr strong ", hf("PreStart", "uRBS_fdr", "strong"),
        ". 30S-seq: strong and mild SDs 5.2- and 2.2-fold over-represented in 806 FarUTR uRBS. The windows differ ",
        "in length (15-45 nt) and longer windows hold more chance matches; the background is matched in length ",
        "and region, not in composition (the composition control of step 16, dG_excess, is not applied here). ",
        "n = 1 per fraction.")
    save_figure(b7_plot, "B7_sd_motifs_WT", 180, 100, b7_caption)

    # B7 (types): the best motif of each uRBS, as in 30S-seq Fig. 4j
    type_levels <- c("3", "4G", "4", "5G", "5", "6G", "6", "7G", "7")
    ty <- groups[group %in% c("Background", "uRBS (rule)") & sd_type != "none", .N, by = .(region, group, sd_type, sd)]
    ty[, share := N / sum(N), by = .(region, group)]
    ty[, sd_type := factor(sd_type, levels = type_levels)]
    b7t <- ggplot(ty, aes(sd_type, share, fill = sd)) +
        geom_col(width = 0.7) +
        facet_grid(group ~ region, labeller = labeller(region = c(FarUTR = "FarUTR", PreStart = "PreStart"))) +
        scale_fill_manual(values = sd_fill, name = NULL) +
        scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
        labs(x = "Matching nucleotides of the best motif (G: with an A-to-G mismatch)",
             y = "Windows with a motif", title = "Types of SD-like motif, wild type") +
        theme_fp() +
        theme(panel.grid.major.x = element_blank())
    b7t_caption <- paste0(
        "B7 (types). The best SD-like motif of each window that has one (classes as in B7), by its number of ",
        "nucleotides matching AGGAGGU; G: with at least one A-to-G mismatch. Top: background windows of step 16; ",
        "bottom: every uRBS by the rule, wild type. As a share of the windows with a motif. Adapted from ",
        "Jagodnik et al. 2025 (30S-seq), Fig. 4j. n = 1 per fraction.")
    save_figure(b7t, "B7_sd_types_WT", 180, 100, b7t_caption)
}

# ---- B8: genes ranked by 30S/70S in PreStart, share with AGGAG (30S-seq Fig. 3b), wild type ----
# 30S-seq ranks by T-30S/Free-30S at PreStart; here 30S/70S (reads per
# million aligned, pseudocount 1) of the PreStart reads (3' end -19 to +2) of
# each gene, genes with >= b8_min_reads PreStart reads in the 30S library.
# Sequence searched: -20 to +2 from the first base of the start codon.
b8_min_reads <- 10
b8_group     <- 50
genome_file  <- if (length(args) >= 4) args[4] else ""
if (genome_file == "" || !file.exists(genome_file)) {
    message("B8 skipped: give the genome FASTA as fourth argument")
} else {
    fa  <- readLines(genome_file)
    chr <- paste(fa[!startsWith(fa, ">")], collapse = "")
    revcomp <- function(x) chartr("ACGT", "TGCA", vapply(strsplit(x, ""), function(v) paste(rev(v), collapse = ""), ""))
    bed <- fread(file.path(results, "07_start_windows", "start_windows.bed"), sep = "\t", header = FALSE,
                 col.names = c("chrom", "from", "to", "gene", "start0", "strand", "locus_tag"))
    bed[, first := start0 + 1]                       # 1-based first base of the start codon
    bed[strand == "+", seq := substring(chr, first - 20, first + 2)]
    bed[strand == "-", seq := revcomp(substring(chr, first - 2, first + 20))]
    stopifnot(mean(substr(bed$seq, 21, 23) %in% c("ATG", "GTG", "TTG")) > 0.95)   # start codons in place

    gr  <- read_table("07_start_windows", "gene_regions.tsv")[genotype == "WT"]
    pre <- dcast(gr, locus_tag + gene ~ subunit, value.var = "PreStart")
    libs <- aligned_all[sample %in% c("30S_WT", "70S_WT")]
    l30 <- libs[sample == "30S_WT", aligned]; l70 <- libs[sample == "70S_WT", aligned]
    pre[is.na(`70S`), `70S` := 0]
    pre <- pre[!is.na(`30S`) & `30S` >= b8_min_reads]
    pre[, ratio := ((`30S` + 1) / l30) / ((`70S` + 1) / l70)]
    pre <- merge(pre, bed[, .(locus_tag, seq)], by = "locus_tag")
    pre[, aggag := grepl("AGGAG", seq, fixed = TRUE)]
    setorder(pre, -ratio)
    pre[, rank := seq_len(.N)]
    pre[, grp := (rank - 1) %/% b8_group]
    bins <- pre[, .(share = mean(aggag), n = .N, mid = mean(rank)), by = grp]
    overall <- mean(pre$aggag)
    wt <- wilcox.test(rank ~ aggag, data = pre)
    sp <- cor.test(bins$grp, bins$share, method = "spearman", exact = FALSE)

    panel_levels <- c("log10 30S/70S in PreStart", "% of genes with AGGAG (per 50)")
    pts <- pre[, .(rank, value = log10(ratio), panel = factor(panel_levels[1], levels = panel_levels))]
    bar <- bins[, .(mid, value = 100 * share, panel = factor(panel_levels[2], levels = panel_levels))]
    b8 <- ggplot() +
        geom_point(data = pts, aes(rank, value), size = 0.5, colour = "#4a5a22") +
        geom_col(data = bar, aes(mid, value), width = b8_group * 0.9, fill = "#e09068", position = "identity") +
        geom_hline(data = data.table(panel = factor(panel_levels[2], levels = panel_levels), y = 100 * overall),
                   aes(yintercept = y), colour = palette_fp[["fg"]], linewidth = 0.3, linetype = "22") +
        facet_grid(panel ~ ., scales = "free_y", switch = "y") +
        labs(x = "Genes ranked by 30S/70S in PreStart", y = NULL,
             title = "Genes ranked by 30S over 70S before the start codon, wild type") +
        theme_fp() +
        theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5))
    b8_caption <- paste0(
        "B8. Wild-type genes with at least ", b8_min_reads, " 30S reads in PreStart (3' end from -19 to +2; ",
        nrow(pre), " genes) ranked by 30S/70S of their PreStart reads (reads per million aligned, pseudocount 1; ",
        "top, log10 scale), and the share of genes whose -20 to +2 sequence holds AGGAG, per group of ", b8_group,
        " genes (bottom; dashed line: all genes, ", percent(overall, accuracy = 1), "). Adapted from Jagodnik et al. ",
        "2025 (30S-seq), Fig. 3b, which ranks by T-30S/Free-30S at PreStart: there is no Free/T split here, so the ",
        "70S stands in for the reference. Ranks of the genes with and without AGGAG: Mann-Whitney p = ",
        signif(wt$p.value, 2), "; Spearman between group and share rho = ", sprintf("%.2f", sp$estimate),
        " (p = ", signif(sp$p.value, 2), "). 30S-seq found AGGAG enriched among the genes with the most T-30S; ",
        "with 30S/70S no such trend is seen here. n = 1 per fraction.")
    save_figure(b8, "B8_prestart_ranking_WT", 180, 110, b8_caption)
}

# ---- C1: 30S and 70S footprint ends around the start codon, genotypes overlaid ----
# Share of the read ends of each library at each offset (summed over lengths),
# so that the shapes compare across depths: does the 30S queue upstream of the
# start codon change in the mutants?
c1_range <- c(-150, 40)
c1_ends <- rbind(read_ends("metagene_5p.tsv", "5' end"), read_ends("metagene_3p.tsv", "3' end"))
c1_ends <- c1_ends[, .(reads = sum(reads)), by = .(subunit, genotype, end, offset)]
c1_ends[, share := reads / sum(reads), by = .(subunit, genotype, end)]
# 30S 3' ends at -20 or upstream: the reads of FarUTR (step 14 regions)
c1_up <- c1_ends[subunit == "30S" & end == "3' end",
                 .(far = sum(share[offset <= -20]), reads = sum(reads)), by = genotype]
c1_ends[, `:=`(genotype = as_genotype(genotype), end = factor(end, levels = c("5' end", "3' end")))]
c1_up[, genotype := as_genotype(genotype)]
setorder(c1_up, genotype)
c1 <- ggplot(c1_ends[offset >= c1_range[1] & offset <= c1_range[2]],
             aes(offset, share, colour = genotype, linetype = genotype)) +
    annotate("rect", xmin = -0.5, xmax = 2.5, ymin = -Inf, ymax = Inf, fill = palette_fp[["soft"]]) +
    geom_vline(xintercept = -19.5, colour = palette_fp[["muted"]], linewidth = 0.3, linetype = "22") +
    geom_line(linewidth = 0.45) +
    facet_grid(end ~ subunit, scales = "free_y") +
    scale_colour_manual(values = genotype_colour, labels = genotype_expr, name = NULL) +
    scale_linetype_manual(values = genotype_line, labels = genotype_expr, name = NULL) +
    scale_x_continuous(breaks = seq(c1_range[1], c1_range[2], 25), expand = expansion(0)) +
    scale_y_continuous(labels = label_percent(accuracy = 0.1)) +
    labs(x = "Position of the read end relative to the start codon (nt; 0 = first base of the start codon)",
         y = "Share of the read ends of each library",
         title = "Footprint ends around start codons, wild type and mutants") +
    theme_fp() +
    theme(panel.spacing = unit(5, "mm"))
c1_caption <- paste0(
    "C1. Read ends around annotated start codons (step 14 windows, -300 to +100; -150 to +40 shown), summed over ",
    "footprint lengths, as a share of all the ends of each library so that the mutant libraries, 8 to 16 times ",
    "shallower in 30S, can be compared by shape. Shaded: the start codon; dashed line: -20, the limit between ",
    "FarUTR and PreStart. 30S 3' ends at -20 or upstream (FarUTR): ",
    paste0(genotype_labels[as.character(c1_up$genotype)], " ", percent(c1_up$far, accuracy = 0.1),
           " of ", format(c1_up$reads, big.mark = ","), collapse = ", "),
    ". One library per fraction and genotype (n = 1); a read in two overlapping windows counts in both.")
save_figure(c1, "C1_metagene_genotypes", 180, 120, c1_caption)

# ---- C2: uRBS per genotype, against the wild type at the same depth (step 15b) ----
urbs_all <- read_table("08_urbs", "urbs_sites.tsv")
c2_obs <- rbind(
    urbs_all[uRBS == "yes", .(n = .N, measure = "uRBS (30S-seq rule)"), by = .(genotype)],
    urbs_all[uRBS_fdr == "yes", .(n = .N, measure = "uRBS_fdr"), by = .(genotype)])
c2_obs <- merge(CJ(genotype = genotype_levels, measure = c("uRBS (30S-seq rule)", "uRBS_fdr")), c2_obs,
                by = c("genotype", "measure"), all.x = TRUE)
c2_obs[is.na(n), n := 0]
rare_file <- file.path(results, "08_urbs", "genotypes", "rarefaction.tsv")
rare <- if (file.exists(rare_file)) fread(rare_file, sep = "\t") else data.table()
c2_rare <- if (nrow(rare)) rbind(
    rare[, .(median = median(urbs), lo = min(urbs), hi = max(urbs), measure = "uRBS (30S-seq rule)"), by = genotype],
    rare[, .(median = median(urbs_fdr), lo = min(urbs_fdr), hi = max(urbs_fdr), measure = "uRBS_fdr"), by = genotype]
) else data.table(genotype = character(), median = numeric(), lo = numeric(), hi = numeric(), measure = character())
c2_obs[, genotype := as_genotype(genotype)]
c2_rare[, genotype := as_genotype(genotype)]
tested_all <- read_table("08_urbs", "tested_genes.tsv")
c2_tested <- tested_all[, .N, by = genotype]
c2 <- ggplot(c2_obs, aes(genotype, n)) +
    geom_col(aes(fill = genotype), width = 0.6, alpha = 0.85) +
    geom_pointrange(data = c2_rare, aes(y = median, ymin = lo, ymax = hi), colour = genotype_colour[["WT"]],
                    shape = 21, fill = palette_fp[["surface"]], size = 0.35, linewidth = 0.5,
                    position = position_nudge(x = 0.38)) +
    geom_text(aes(label = n), vjust = -0.4, size = 2.6, colour = palette_fp[["fg"]], family = font_body) +
    facet_wrap(~ measure, scales = "free_y") +
    scale_fill_manual(values = genotype_colour, guide = "none") +
    scale_x_discrete(labels = genotype_expr) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "uRBS called", title = "Upstream 30S binding sites per genotype") +
    theme_fp() +
    theme(panel.grid.major.x = element_blank(), panel.spacing = unit(6, "mm"))
# genes with a uRBS in each mutant: also in the wild type? tested there?
genes_urbs <- urbs_all[uRBS == "yes", .(genes = list(unique(gene))), by = genotype]
gset <- function(g) { x <- genes_urbs[genotype == g, genes]; if (length(x)) x[[1]] else character() }
wt_tested <- tested_all[genotype == "WT", gene]
mut_text <- vapply(setdiff(genotype_levels, "WT"), function(g) {
    gs <- gset(g)
    if (!length(gs)) return(paste0(genotype_labels[[g]], " none"))
    paste0(genotype_labels[[g]], " ", paste(sort(gs), collapse = ", "), " (", sum(gs %in% gset("WT")),
           " with a uRBS in the wild type, ", sum(gs %in% wt_tested), " tested there)")
}, character(1))
c2_caption <- paste0(
    "C2. uRBS called in each genotype (bars; step 15): by the 30S-seq rule, and those that also pass the FDR of ",
    "the position null. Open points: the wild type subsampled to the 30S and 70S depth of each mutant and called ",
    "again (step 15b; median and range of ", if (nrow(rare)) max(rare$rep) else 0, " subsamples), drawn next to ",
    "the mutant it matches. Genes tested (>= 10 30S Start reads): ",
    paste0(genotype_labels[as.character(c2_tested$genotype)], " ", c2_tested$N, collapse = ", "),
    ". The mutants have fewer uRBS than the wild type at their depth, so the drop is not only depth. Genes with ",
    "a uRBS in the mutants: ", paste(mut_text, collapse = "; "), ". One library per fraction and genotype (n = 1).")
save_figure(c2, "C2_urbs_genotypes", 150, 85, c2_caption)

# ---- C3: the wild-type uRBS_fdr sites in each mutant (step 15b) ----
# Two measures of a site's 30S signal in the mutant relative to the wild type:
# site / Start (the measure of the rule) and site / rest of the start window
# (independent of the Start reads, which drop in the mutants).
cmp_file <- file.path(results, "08_urbs", "genotypes", "site_comparison.tsv")
if (!file.exists(cmp_file)) {
    message("C3 skipped: no 08_urbs/genotypes/site_comparison.tsv (step 15b)")
} else {
    cmp <- fread(cmp_file, sep = "\t")
    cmp <- cmp[is.finite(log2_site_start) & is.finite(log2_site_window)]
    cmp[, genotype := as_genotype(genotype)]
    cmp[, signif := fifelse(p_site_window <= 0.05, "p <= 0.05 (site / window)", "p > 0.05")]
    c3_lim <- max(abs(c(cmp$log2_site_start, cmp$log2_site_window)))
    c3 <- ggplot(cmp, aes(log2_site_start, log2_site_window)) +
        geom_hline(yintercept = 0, colour = palette_fp[["muted"]], linewidth = 0.3) +
        geom_vline(xintercept = 0, colour = palette_fp[["muted"]], linewidth = 0.3) +
        geom_abline(slope = 1, intercept = 0, colour = palette_fp[["muted"]], linewidth = 0.25, linetype = "22") +
        geom_point(aes(size = mut_site, colour = region, shape = signif), alpha = 0.85, stroke = 0.6) +
        facet_wrap(~ genotype, labeller = labeller(genotype = as_labeller(genotype_math, label_parsed))) +
        scale_colour_manual(values = c(FarUTR = "#e09068", PreStart = "#4a5a22"), name = NULL) +
        scale_shape_manual(values = c("p <= 0.05 (site / window)" = 16, "p > 0.05" = 1), name = NULL) +
        scale_size(range = c(1.2, 4), trans = "sqrt", name = "Site reads\nin the mutant", breaks = c(5, 20, 80)) +
        guides(shape = guide_legend(override.aes = list(size = 2.5)),
               colour = guide_legend(override.aes = list(size = 2.5))) +
        coord_equal(xlim = c(-c3_lim, c3_lim), ylim = c(-c3_lim, c3_lim)) +
        labs(x = "log2 (site / Start), mutant over wild type", y = "log2 (site / rest of the window),\nmutant over wild type",
             title = "Wild-type uRBS_fdr sites in the mutants") +
        theme_fp() +
        theme(legend.position = "right", panel.spacing = unit(6, "mm"))
    c3_n <- cmp[, .(n = .N, up_start = sum(log2_site_start > 0), up_window = sum(log2_site_window > 0)), by = genotype]
    setorder(c3_n, genotype)
    c3_caption <- paste0(
        "C3. The ", uniqueN(cmp[, .(locus_tag, site_start)]), " wild-type uRBS_fdr sites (step 15) counted in each ",
        "mutant with the same coordinates (step 15b): 30S reads on the site over the Start reads of its gene ",
        "(x, the measure of the 30S-seq rule) and over the rest of the gene's start window (y, independent of ",
        "the Start reads), each as log2 of mutant over wild type. Dashed: x = y. Filled: Fisher p <= 0.05 for ",
        "site / window; point size: site reads in the mutant (most sites have fewer than 10). Sites: ",
        paste0(genotype_labels[as.character(c3_n$genotype)], " ", c3_n$n, " (", c3_n$up_start, " up by site / Start, ",
               c3_n$up_window, " up by site / window)", collapse = "; "),
        ". In the mutants the 30S share on the start codon drops, which raises site / Start on its own: points ",
        "right of the dashed line. Sign tests over the sites in reports/genotype_comparison.tsv. One library per ",
        "fraction and genotype (n = 1): per-site p-values are descriptive.")
    save_figure(c3, "C3_sites_in_mutants", 180, 95, c3_caption)
}

# ---- C4: overlap with the uRBS of 30S-seq (Jagodnik et al. 2025, Table 3), wild type ----
# Independent data and protocol: is a 30S-seq uRBS found where these data call
# one? Overlap: the two intervals (5' to 3' end, from the start codon) share at
# least one nucleotide in the same gene (matched by gene name).
s30_file <- if (length(args) >= 6) args[6] else ""
if (s30_file == "" || !file.exists(s30_file) || !requireNamespace("readxl", quietly = TRUE)) {
    message("C4 skipped: give the 30S-seq supplementary table (media-2.xlsx) as sixth argument; needs readxl")
} else {
    t3 <- as.data.table(suppressMessages(readxl::read_excel(s30_file, "uRBSs and longRBSs", col_names = FALSE,
                                                            col_types = "text")))
    t3[, row := .I]
    # uRBS first; the longRBS follow after an empty row
    gap <- t3[is.na(...1) & is.na(...2) & row > 5, min(row)]
    t3 <- t3[grepl("^-?[0-9]+$", ...4)]
    s30 <- t3[, .(gene = ...2, utr = as.numeric(...3), s5 = as.numeric(...4), s3 = as.numeric(...5),
                  type = fifelse(row < gap, "uRBS", "longRBS"))]
    s30_urbs <- s30[type == "uRBS"]
    sites_wt <- urbs_all[genotype == "WT"]
    tested_wt <- tested_all[genotype == "WT"]
    overlaps <- function(g, a, b, ref) nrow(ref[gene == g & s5 <= b & s3 >= a]) > 0

    # ---- C4: share of our FarUTR sites on a 30S-seq uRBS, by class ----
    far <- sites_wt[region == "FarUTR"]
    far[, cls := fifelse(uRBS_fdr == "yes", "uRBS_fdr", fifelse(uRBS == "yes", "uRBS", "site"))]
    far[, hit := mapply(overlaps, gene, site_start, site_end, MoreArgs = list(ref = s30_urbs))]
    c4_tab <- far[, .(n = .N, hit = sum(hit)), by = cls]
    c4_tab[, `:=`(share = hit / n, cls = factor(cls, levels = c("site", "uRBS", "uRBS_fdr")))]
    fisher_vs_site <- function(cl) {
        a <- c4_tab[cls == cl]; b <- c4_tab[cls == "site"]
        fisher.test(matrix(c(a$hit, a$n - a$hit, b$hit, b$n - b$hit), 2))$p.value
    }
    c4_tab[, p := fifelse(cls == "site", NA_real_, vapply(as.character(cls), fisher_vs_site, numeric(1)))]
    fwrite(c4_tab[order(cls), .(class = cls, sites = n, on_30Sseq_uRBS = hit, share = round(share, 3),
                                fisher_p_vs_other_sites = signif(p, 3))],
           file.path(outdir, "C4_overlap_counts.tsv"), sep = "\t")
    c4_tab[, label := paste0(hit, " / ", n, fifelse(is.na(p), "", paste0("\np = ", signif(p, 2))))]
    c4_colour <- c(site = "#7a7f86", uRBS = "#e09068", uRBS_fdr = "#4a5a22")
    c4 <- ggplot(c4_tab, aes(cls, share, fill = cls)) +
        geom_col(width = 0.6, alpha = 0.85) +
        geom_text(aes(label = label), vjust = -0.25, size = 2.6, lineheight = 0.9, colour = palette_fp[["fg"]],
                  family = font_body) +
        scale_fill_manual(values = c4_colour, guide = "none") +
        scale_x_discrete(labels = c(site = "Other sites", uRBS = "uRBS\n(rule only)", uRBS_fdr = "uRBS_fdr")) +
        scale_y_continuous(labels = label_percent(), limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
        labs(x = NULL, y = "FarUTR sites on a 30S-seq uRBS",
             title = "Wild-type FarUTR sites found by 30S-seq") +
        theme_fp() +
        theme(panel.grid.major.x = element_blank())
    c4_caption <- paste0(
        "C4. Wild-type FarUTR sites of step 15 (3' end at -20 or upstream) that overlap one of the ",
        nrow(s30_urbs), " uRBS of 30S-seq (Jagodnik et al. 2025, Table 3: Free- and translating 30S, ",
        "three replicates, an independent protocol) in the same gene, by class. p: Fisher's exact test against ",
        "the other sites. The other sites are 30S peaks too, and 30S-seq often calls several uRBS in one 5'UTR (",
        nrow(s30_urbs), " uRBS in ", uniqueN(s30_urbs$gene), " genes), so ", percent(c4_tab[cls == "site", share]),
        " of them already fall on one; the uRBS_fdr do ", sprintf("%.1f", c4_tab[cls == "uRBS_fdr", share] /
        c4_tab[cls == "site", share]), " times as often, the rule-only uRBS ", sprintf("%.1f", c4_tab[cls == "uRBS",
        share] / c4_tab[cls == "site", share]), " times. Genes matched by name; 30S-seq longRBS (",
        nrow(s30[type == "longRBS"]), ", around the ",
        "start codon) not counted. One library per fraction here (n = 1).")
    save_figure(c4, "C4_overlap_30Sseq_WT", 120, 95, c4_caption)

    # ---- C4b: what became of each 30S-seq uRBS in these data ----
    s30_urbs[, tested := gene %in% tested_wt$gene]
    s30_urbs <- merge(s30_urbs, tested_wt[, .(gene, our_utr = utr_length)], by = "gene", all.x = TRUE)
    best_class <- function(g, a, b) {
        s <- sites_wt[gene == g & site_start <= b & site_end >= a]
        if (!nrow(s)) "No site" else if (any(s$uRBS_fdr == "yes")) "uRBS_fdr" else if (any(s$uRBS == "yes"))
            "uRBS (rule only)" else "Site, not a uRBS"
    }
    s30_urbs[, fate := "Gene not tested"]
    s30_urbs[tested == TRUE & s5 < -our_utr, fate := "Upstream of our 5' region"]
    s30_urbs[tested == TRUE & s5 >= -our_utr, fate := mapply(best_class, gene, s5, s3)]
    fate_levels <- c("uRBS_fdr", "uRBS (rule only)", "Site, not a uRBS", "No site", "Upstream of our 5' region")
    fate_colour <- c("uRBS_fdr" = "#4a5a22", "uRBS (rule only)" = "#e09068", "Site, not a uRBS" = "#7a7f86",
                     "No site" = "#d8ddcd", "Upstream of our 5' region" = "#f3c3a5")
    bins <- c(-Inf, -200, -100, -50, -21)
    bin_labels <- c("-200 or\nupstream", "-199 to\n-100", "-99 to\n-50", "-49 to\n-21")
    s30_urbs[, bin := cut(s3, bins, labels = bin_labels)]
    c4b_d <- s30_urbs[fate != "Gene not tested", .N, by = .(bin, fate)]
    c4b_d[, fate := factor(fate, levels = rev(fate_levels))]
    c4b <- ggplot(c4b_d, aes(bin, N, fill = fate)) +
        geom_col(width = 0.65) +
        scale_fill_manual(values = fate_colour, breaks = fate_levels, name = NULL) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
        labs(x = "3' end of the 30S-seq uRBS relative to the start codon (nt)", y = "30S-seq uRBS",
             title = "30S-seq uRBS in the genes tested here") +
        theme_fp() +
        theme(legend.position = "right", panel.grid.major.x = element_blank())
    fates <- s30_urbs[, .N, by = fate]
    fn <- function(f) { x <- fates[fate == f, N]; if (length(x)) x else 0L }
    named <- function(g) {
        x <- s30[gene == g]
        if (!nrow(x)) return(paste0(g, ": not in Table 3"))
        paste0(g, ": ", paste0(x$type, " ", x$s5, " to ", x$s3, collapse = ", "), " (",
               if (g %in% tested_wt$gene) "tested here" else "not tested here", ")")
    }
    c4b_caption <- paste0(
        "C4b. The ", nrow(s30_urbs), " uRBS of 30S-seq (Table 3) in these wild-type data. ", fn("Gene not tested"),
        " are in genes not tested here (fewer than 10 30S Start reads, no confirmed RegulonDB TSS or another ",
        "gene name) and are not drawn. The other ", nrow(s30_urbs) - fn("Gene not tested"), ", in ",
        uniqueN(s30_urbs[tested == TRUE, gene]), " genes, by the position of their 3' end: overlapped by a ",
        "uRBS_fdr (", fn("uRBS_fdr"), "), a uRBS by the rule only (", fn("uRBS (rule only)"), "), another site ",
        "of step 15 (", fn("Site, not a uRBS"), "), no site (", fn("No site"), "), or upstream of the 5' region ",
        "used here (", fn("Upstream of our 5' region"), "; 30S-seq takes the most distal known TSS). ",
        "Most 30S-seq uRBS in tested genes are seen as 30S sites here, few pass the uRBS rule: one library per ",
        "fraction here against three replicates and two 30S fractions there. Named genes: ",
        paste(vapply(c("focA", "skp", "tisB"), named, character(1)), collapse = "; "), ".")
    save_figure(c4b, "C4b_30Sseq_recovery_WT", 170, 90, c4b_caption)
    fwrite(s30_urbs[order(gene, s5)], file.path(outdir, "C4_30Sseq_uRBS_matches.tsv"), sep = "\t")
}

# ---- C5, C6: accessibility of the uRBS (step 17), wild type ----
# Classes of step 16: uRBS_fdr (uRBS that pass the empirical FDR), uRBS (the
# 30S-seq rule only), other sites tested, and background windows of the same
# length and region drawn from the tested 5' regions.
access_file <- file.path(results, "10_access", "access_sites.tsv")
if (!file.exists(access_file)) {
    message("C5, C6 skipped: no 10_access/access_sites.tsv (step 17)")
} else {
    class_levels  <- c("background", "site", "uRBS", "uRBS_fdr")
    class_labels  <- c(background = "Background", site = "Other sites", uRBS = "uRBS\n(rule only)",
                       uRBS_fdr = "uRBS_fdr")
    class_colour  <- c(background = "#b9c0ae", site = "#7a7f86", uRBS = "#e09068", uRBS_fdr = "#4a5a22")
    region_labels <- c(FarUTR = "FarUTR (3' end at -20 or upstream)", PreStart = "PreStart (3' end -19 to +2)")

    acc <- fread(access_file, sep = "\t")[genotype == "WT"]
    acc[, class := factor(class, levels = class_levels)]
    summ <- fread(file.path(results, "10_access", "access_summary.tsv"), sep = "\t")[genotype == "WT"]
    stat <- function(r, c, m) as.numeric(summ[region == r & class == c & metric == m, value])
    med  <- function(r, c, m) stat(r, c, paste0("median_", m))
    bgm  <- function(r, m) stat(r, "uRBS_fdr", paste0("median_", m, "_background"))
    pmw  <- function(r, c, m) stat(r, c, paste0("mann_whitney_p_", m))
    f2   <- function(x) sprintf("%.2f", x)

    # ---- C5: three measures per class, against the background ----
    metric_levels <- c("acc", "dG_open_gc", "dG_total")
    metric_labels <- c(acc        = "Mean P(unpaired) per base\n(higher: more open)",
                       dG_open_gc = "Opening energy minus\nits G+C fit (kcal/mol)\n(lower: more open)",
                       dG_total   = "Anti-SD duplex + opening\n(kcal/mol)\n(lower: stronger)")
    long <- melt(acc, id.vars = c("id", "class", "region"), measure.vars = metric_levels,
                 variable.name = "metric", value.name = "value")
    long[, metric := factor(metric, levels = metric_levels)]
    bg_median <- long[class == "background", .(median = median(value)), by = .(region, metric)]
    # Mann-Whitney p against the background, above each class
    lab <- long[class != "background", .(n = .N), by = .(region, metric, class)]
    lab[, p := mapply(pmw, region, as.character(class), as.character(metric))]
    lab[, label := paste0("p = ", signif(p, 2))]
    tops <- long[, .(top = max(value), bottom = min(value)), by = metric]   # one height per row
    lab <- merge(lab, tops, by = "metric")
    lab[, y := top + 0.04 * (top - bottom)]

    c5 <- ggplot(long, aes(class, value)) +
        geom_hline(data = bg_median, aes(yintercept = median), colour = palette_fp[["muted"]],
                   linewidth = 0.3, linetype = "22") +
        geom_boxplot(aes(fill = class), outlier.shape = NA, width = 0.6, colour = palette_fp[["fg"]],
                     linewidth = 0.3, alpha = 0.35) +
        geom_jitter(data = long[class == "site"], colour = class_colour[["site"]],
                    width = 0.18, height = 0, size = 0.3, alpha = 0.35) +
        geom_jitter(data = long[class %in% c("uRBS", "uRBS_fdr")], aes(colour = class),
                    width = 0.15, height = 0, size = 1.1, alpha = 0.9) +
        geom_text(data = lab, aes(y = y, label = label), size = 2.4, colour = palette_fp[["fg"]],
                  family = font_body, vjust = 0) +
        facet_grid(metric ~ region, scales = "free_y", switch = "y",
                   labeller = labeller(metric = metric_labels, region = region_labels)) +
        scale_fill_manual(values = class_colour, guide = "none") +
        scale_colour_manual(values = class_colour, guide = "none") +
        scale_x_discrete(labels = class_labels) +
        scale_y_continuous(expand = expansion(mult = c(0.04, 0.12))) +
        labs(x = NULL, y = NULL, title = "Accessibility of the upstream 30S binding sites, wild type") +
        theme_fp() +
        theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5),
              panel.grid.major.x = element_blank(), panel.spacing = unit(4, "mm"))

    nn <- dcast(long[metric == "acc", .N, by = .(region, class)], region ~ class, value.var = "N")
    c5_caption <- paste0(
        "C5. Accessibility of the sites of step 15 in the wild type (step 17), against background windows of the ",
        "same length and region drawn from the 5' regions tested (step 16, 10 per site). Each gene's 5' region is ",
        "folded locally with RNAplfold (ViennaRNA 2.7.0, -W 150 -L 100) from its TSS to +150 in the ORF. Top: mean ",
        "probability that each base of the window is unpaired. Middle: energy to open the whole window minus the ",
        "value its G+C and length predict (least squares on the background windows of the same region): the ",
        "composition control. Bottom: duplex with the anti-SD (3' end of the 16S rRNA, RNAduplex) plus the ",
        "energy to open the paired bases. Boxes: quartiles and whiskers; points: one site each; dashed line: ",
        "background median; p: two-sided Mann-Whitney against the background. Windows per class: ",
        paste0(nn$region, " background ", format(nn$background, big.mark = ","), ", other sites ", nn$site,
               ", uRBS ", nn$uRBS, ", uRBS_fdr ", nn$uRBS_fdr, collapse = "; "),
        ". The FarUTR uRBS_fdr sites are less open than background (median ", f2(med("FarUTR", "uRBS_fdr", "acc")),
        " against ", f2(bgm("FarUTR", "acc")), "), as much as their G+C predicts; the PreStart uRBS_fdr sites are ",
        "somewhat more open than their composition predicts (", f2(med("PreStart", "uRBS_fdr", "dG_open_gc")),
        " against ", f2(bgm("PreStart", "dG_open_gc")), " kcal/mol). One library per fraction (n = 1); the ",
        "background is matched in region, not in distance to the TSS. {D}rbfA and {D}ksgA (3 uRBS_fdr each) are ",
        "not drawn: see 10_access/access_summary.tsv.")
    save_figure(c5, "C5_accessibility_WT", 180, 170, c5_caption)

    # ---- C6: anti-SD duplex against the energy to open its bases ----
    # dG_total = duplex + opening: the dotted lines are equal dG_total.
    xlim6 <- c(-12, 1); ylim6 <- c(0, 12)
    pts <- acc[class %in% c("uRBS", "uRBS_fdr")]
    iso <- data.table(total = seq(-8, 8, 4))
    # label each line where it leaves the panel: left edge, else right edge
    iso[, `:=`(lx = fifelse(total - xlim6[1] <= ylim6[2], xlim6[1], xlim6[2]),
               ly = fifelse(total - xlim6[1] <= ylim6[2], total - xlim6[1], total - xlim6[2]))]
    iso[, label := paste0(fifelse(total > 0, "+", ""), total)]
    c6 <- ggplot(acc[class == "background"], aes(dG, dG_open_pair)) +
        geom_bin_2d(binwidth = c(0.5, 0.5)) +
        scale_fill_gradient(low = "#eef0e8", high = "#6f7764", name = "Background\nwindows") +
        geom_abline(data = iso, aes(intercept = total, slope = -1), colour = palette_fp[["muted"]],
                    linewidth = 0.25, linetype = "13") +
        geom_label(data = iso, aes(lx, ly, label = label), inherit.aes = FALSE, size = 2.3,
                   colour = palette_fp[["muted"]], fill = palette_fp[["surface"]], label.size = 0,
                   label.padding = unit(0.6, "mm"), family = font_body) +
        geom_point(data = pts, aes(colour = class), size = 1.4, alpha = 0.9) +
        scale_colour_manual(values = class_colour, labels = class_labels, name = NULL) +
        facet_wrap(~ region, labeller = as_labeller(region_labels)) +
        coord_cartesian(xlim = xlim6, ylim = ylim6) +
        labs(x = "Duplex with the anti-SD (kcal/mol; lower: stronger pairing)",
             y = "Energy to open the paired bases (kcal/mol)",
             title = "Pairing with the anti-SD and the cost of opening it, wild type") +
        theme_fp() +
        theme(legend.position = "right", panel.spacing = unit(5, "mm"),
              legend.title = element_text(size = 8))
    shown <- acc[class %in% c("background", "uRBS", "uRBS_fdr")]
    off <- shown[dG < xlim6[1] | dG > xlim6[2] | dG_open_pair < ylim6[1] | dG_open_pair > ylim6[2], .N]
    c6_caption <- paste0(
        "C6. The two parts of dG_total (C5, bottom) for each window of the wild type: the duplex with the anti-SD ",
        "(step 16, RNAduplex) and the energy to open the paired bases in the folded 5' region (step 17, RNAplfold). ",
        "Grey: background windows, binned; points: uRBS (rule only) and uRBS_fdr. Dotted lines: equal dG_total ",
        "(duplex + opening, labelled in kcal/mol); a site down and to the left pairs strongly at little ",
        "cost. Median dG_total, uRBS_fdr against background: FarUTR ", f2(med("FarUTR", "uRBS_fdr", "dG_total")),
        " against ", f2(bgm("FarUTR", "dG_total")), " (p = ", signif(pmw("FarUTR", "uRBS_fdr", "dG_total"), 2),
        "), PreStart ", f2(med("PreStart", "uRBS_fdr", "dG_total")), " against ", f2(bgm("PreStart", "dG_total")),
        " (p = ", signif(pmw("PreStart", "uRBS_fdr", "dG_total"), 2), "). ", off, " of the windows drawn fall ",
        "outside the axes. One library per fraction (n = 1).")
    save_figure(c6, "C6_pairing_opening_WT", 180, 90, c6_caption)
}

# ---- C7, C8: conservation of the uSD position in related bacteria (step 19), wild type ----
# Groups of step 19: uSD (SD-like motif inside a FarUTR uRBS), uSD_fdr (of a
# uRBS_fdr), other_same (other SD-like motifs of the FarUTR of the same genes),
# other_all (FarUTR SD-like motifs of every tested gene outside the uRBS) and
# the canonical SD (-19 to -3), the positive control. A motif is conserved in a
# genome when the ortholog has an SD-like motif of the same class or stronger
# ending within 10 nt of the same distance to the start codon.
cons_file  <- file.path(results, "12_conservation", "conservation_summary.tsv")
panel_file <- if (length(args) >= 5) args[5] else file.path(script_dir, "..", "assets", "conservation_panel.tsv")
if (!file.exists(cons_file) || !file.exists(panel_file)) {
    message("C7, C8 skipped: no 12_conservation/conservation_summary.tsv (step 19) or no panel")
} else {
    cons  <- fread(cons_file, sep = "\t", colClasses = list(character = c("threshold", "value")))[genotype == "WT"]
    panel <- fread(panel_file, sep = "\t")[role != "query"]
    setorder(panel, rank, accession)
    t_cons <- "4"   # mild and strong motifs (score >= 4)
    cgroup_levels <- c("canonical", "uSD", "uSD_fdr", "other_same", "other_all")
    cgroup_labels <- c(canonical = "Canonical SD (control)", uSD = "uSD", uSD_fdr = "uSD_fdr",
                       other_same = "Other motifs,\nsame 5'UTRs", other_all = "Other motifs,\nall genes")
    cgroup_colour <- c(canonical = "#4a5a22", uSD = "#e09068", uSD_fdr = "#b8804a",
                       other_same = "#7a7f86", other_all = "#b9c0ae")
    cgroup_line   <- c(canonical = "solid", uSD = "solid", uSD_fdr = "solid",
                       other_same = "dashed", other_all = "dotdash")
    cval <- function(g, s, m) as.numeric(cons[threshold == t_cons & group == g & species == s & metric == m, value])

    # ---- C7: observed / expected per genome, ordered by distance to E. coli ----
    # Species names in italics; a capitalised word after the genus (serovar) stays upright.
    sp_math <- vapply(strsplit(panel$short, " "), function(w) {
        parts <- ifelse(seq_along(w) > 1 & grepl("^[A-Z]", w), sprintf('"%s"', w), sprintf('italic("%s")', w))
        paste(parts, collapse = "~")
    }, character(1))
    names(sp_math) <- panel$accession
    # one strip per rank: the genera if one or two, else the families
    rank_label <- panel[, .(label = {
        genera <- unique(sub(" .*", "", species))
        if (all(role == "distant")) "Distant"
        else if (length(genera) <= 2) paste(genera, collapse = ", ") else paste(unique(clade), collapse = ", ")
    }), by = rank]
    rank_label[, label := vapply(label, function(x) paste(strwrap(x, 18), collapse = "\n"), character(1))]
    c7_groups <- c("canonical", "uSD", "other_same", "other_all")
    oe <- cons[threshold == t_cons & group %in% c7_groups & metric %in% c("obs_exp", "with_ortholog") &
               species %in% panel$accession]
    oe <- dcast(oe, group + species ~ metric, value.var = "value")
    oe[, `:=`(obs_exp = as.numeric(obs_exp), with_ortholog = as.numeric(with_ortholog))]
    oe <- merge(oe, panel[, .(species = accession, rank)], by = "species")
    oe[, `:=`(group = factor(group, levels = c7_groups),
              species = factor(species, levels = panel$accession),
              rank = factor(rank, levels = rank_label$rank, labels = rank_label$label))]

    c7 <- ggplot(oe[!is.na(obs_exp)], aes(species, obs_exp, colour = group, group = group)) +
        geom_hline(yintercept = 1, colour = palette_fp[["muted"]], linewidth = 0.3, linetype = "22") +
        geom_line(data = oe[!is.na(obs_exp), if (.N > 1) .SD, by = .(rank, group)],
                  aes(linetype = group), linewidth = 0.5) +
        geom_point(aes(size = with_ortholog), alpha = 0.9) +
        facet_grid(~ rank, scales = "free_x", space = "free_x") +
        scale_colour_manual(values = cgroup_colour, labels = cgroup_labels, name = NULL) +
        scale_linetype_manual(values = cgroup_line, labels = cgroup_labels, name = NULL) +
        scale_size_area(max_size = 3, name = "Motifs with\nan ortholog", breaks = c(10, 50, 300)) +
        scale_x_discrete(labels = function(b) parse(text = sp_math[b])) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = "Conserved motifs, observed / expected by chance",
             title = "Conservation of the SD-like motif position in related bacteria, wild type") +
        guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1)) +
        theme_fp() +
        theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid.major.x = element_blank(),
              panel.spacing = unit(2, "mm"), legend.position = "right", strip.text = element_text(size = 7))

    f2c <- function(x) sprintf("%.2f", x)
    mw_c <- function(cmp) signif(cval(cmp, "gradient", "mann_whitney_p_excess"), 2)
    nmot <- function(g) cval(g, "gradient", "motifs")
    distant <- panel[role == "distant", short]
    c7_caption <- paste0(
        "C7. For each SD-like motif of the wild-type 5'UTRs (mild or strong: score >= 4 against AGGAGGU, as in ",
        "B7), the orthologous gene of each related genome (DIAMOND reciprocal best hit) is checked for an SD-like ",
        "motif at least as strong ending within 10 nt of the same distance to the start codon (FarUTR motifs: ",
        "not past -20). Expected: the chance of finding one by position alone in that ortholog's 5' region. ",
        "Points: observed / expected per genome (dashed line: chance); point size: motifs with an ortholog in ",
        "that genome. Genomes ordered by distance to E. coli; ", paste(distant, collapse = ", "), " is a distant ",
        "contrast outside the Enterobacterales. Pooled over the gradient: canonical SD ",
        f2c(cval("canonical", "gradient", "obs_exp")), " (", nmot("canonical"), " motifs), uSD ",
        f2c(cval("uSD", "gradient", "obs_exp")), " (", nmot("uSD"), "), other motifs of the same 5'UTRs ",
        f2c(cval("other_same", "gradient", "obs_exp")), " (", nmot("other_same"), "), other FarUTR motifs of all ",
        "tested genes ", f2c(cval("other_all", "gradient", "obs_exp")), " (", nmot("other_all"), "). ",
        "The canonical SD stays near ", f2c(cval("canonical", "gradient", "obs_exp")), " across the gradient; ",
        "the other FarUTR motifs fall with distance; the uSD lie above them at intermediate distance and with ",
        "them in the outgroups, on ", nmot("uSD"), " motifs only (see C8 for the test). One library per ",
        "fraction (n = 1); uSD_fdr and the weak motifs (score 3) are in 12_conservation/conservation_summary.tsv.")
    save_figure(c7, "C7_conservation_species_WT", 180, 100, c7_caption)

    # ---- C8: excess conservation per motif over the gradient ----
    mot_file <- file.path(results, "12_conservation", "conservation_motifs.tsv")
    if (file.exists(mot_file)) {
        mot <- fread(mot_file, sep = "\t")[genotype == "WT" & threshold == as.integer(t_cons) &
                                           role == "gradient" & ortholog == "yes"]
        ex <- mot[group %in% cgroup_levels, .(excess = (sum(conserved) - sum(expected)) / .N, n = .N),
                  by = .(group, locus_tag, motif, end)]
        ex[, group := factor(group, levels = cgroup_levels)]
        cmp <- data.table(group = c("canonical", "uSD", "uSD_fdr", "other_same"),
                          key_cmp = c("canonical|other_all", "uSD|other_all", "uSD_fdr|other_all", "uSD|other_same"))
        cmp[, p := vapply(key_cmp, mw_c, numeric(1))]
        cmp[, label := paste0("vs ", fifelse(key_cmp == "uSD|other_same", "uSD", "all"), ": p = ", p)]
        cmp[group == "other_same", label := paste0("uSD vs these: p = ", p)]
        cmp[, group := factor(group, levels = cgroup_levels)]
        ytop <- max(ex$excess)
        c8 <- ggplot(ex, aes(group, excess)) +
            geom_hline(yintercept = 0, colour = palette_fp[["muted"]], linewidth = 0.3, linetype = "22") +
            geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.6, colour = palette_fp[["fg"]],
                         linewidth = 0.3, alpha = 0.35) +
            geom_jitter(aes(colour = group), width = 0.15, height = 0, size = 0.8, alpha = 0.7) +
            geom_text(data = cmp, aes(group, ytop * 1.08, label = label), size = 2.4,
                      colour = palette_fp[["fg"]], family = font_body) +
            scale_fill_manual(values = cgroup_colour, guide = "none") +
            scale_colour_manual(values = cgroup_colour, guide = "none") +
            scale_x_discrete(labels = cgroup_labels) +
            labs(x = NULL, y = "Excess conservation per motif\n(conserved - expected) / genomes with an ortholog",
                 title = "Is the uSD position more conserved than other SD-like motifs?") +
            theme_fp() +
            theme(panel.grid.major.x = element_blank())
        nmw <- ex[, .N, by = group][order(group)]
        c8_caption <- paste0(
            "C8. Excess conservation of each wild-type SD-like motif (score >= 4) over the ",
            nrow(panel[role == "gradient"]), " genomes of the gradient (C7; ", paste(distant, collapse = ", "),
            " left out): genomes where the motif is conserved minus those expected by chance, divided by the ",
            "genomes with an ortholog. 0: no more than chance; points: one motif each. Motifs per group: ",
            paste0(nmw$group, " ", nmw$N, collapse = ", "), ". p: two-sided Mann-Whitney against the other FarUTR ",
            "motifs of all tested genes (\"all\"), or of uSD against the other motifs of the same 5'UTRs. The ",
            "canonical SD is far more conserved than the FarUTR motifs (positive control); the uSD are not ",
            "clearly more conserved than the other FarUTR motifs (uSD vs all p = ", mw_c("uSD|other_all"),
            ", vs same 5'UTRs p = ", mw_c("uSD|other_same"), "). With ", nmot("uSD"), " uSD the test detects only ",
            "a large difference. One library per fraction (n = 1).")
        save_figure(c8, "C8_conservation_excess_WT", 160, 100, c8_caption)
    }
}
