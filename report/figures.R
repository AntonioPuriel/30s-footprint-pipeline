#!/usr/bin/env Rscript
# Figures from the pipeline results (docs/figures_plan.md).
#
# Usage: Rscript report/figures.R <results dir> [<output dir>]
#   output dir: <results dir>/figures by default
#
# Writes each figure as PDF and PNG, with a caption in <id>.caption.txt.
#   A1  footprint length density, 30S and 70S, one line per genotype (NAR Fig. 3C, D)
#   A2  metagene of 5' and 3' ends around the start codon, by footprint length
#       (NAR Fig. 4A-D): WT in the main figure, every sample in A2_all_samples
#   A3  initiator vs elongator tRNA reads, 30S and 70S, by genotype (NAR Fig. 5A)
#
# Needs R >= 4.1 with ggplot2, data.table and scales; ragg and systemfonts
# for the PNG files with the report fonts (report/fonts), if installed.

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript report/figures.R <results dir> [<output dir>]")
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
