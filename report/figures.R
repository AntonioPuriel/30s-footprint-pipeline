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
#
# Needs R >= 4.1 with ggplot2, data.table and scales; ragg for the PNG files
# if installed.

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

# ---- Style: the same colour and line type for each genotype in every figure ----
# Categorical slots 1-3 of the dataviz reference palette, checked for colour
# blindness (worst adjacent pair deltaE 12.6, deutan). Orange and aqua are
# below 3:1 on white: the line type and direct labels carry identity too.
genotype_levels <- c("WT", "rbfA", "ksgA")
# Plot labels as plotmath (R < 4.2 on Windows does not draw UTF-8 text);
# the captions (text files) use the plain names.
# In captions "{D}" stands for the Greek Delta: save_figure() writes its UTF-8
# bytes directly, because R < 4.2 on Windows re-encodes non-ASCII text.
genotype_labels <- c(WT = "WT", rbfA = "{D}rbfA", ksgA = "{D}ksgA")
genotype_math   <- c(WT = "WT", rbfA = "Delta*italic(rbfA)", ksgA = "Delta*italic(ksgA)")
genotype_expr   <- parse(text = genotype_math)
genotype_colour <- c(WT = "#257de0", rbfA = "#f47230", ksgA = "#00b894")
genotype_line   <- c(WT = "solid", rbfA = "dashed", ksgA = "dotdash")
# Sequential (magnitude): one blue ramp, steps 250 -> 700
ramp <- c("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e")

theme_fp <- function(base_size = 9) {
    theme_minimal(base_size = base_size) +
        theme(
            panel.grid.minor = element_blank(),
            panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
            axis.line        = element_line(colour = "grey40", linewidth = 0.3),
            axis.ticks       = element_line(colour = "grey40", linewidth = 0.3),
            strip.text       = element_text(face = "bold", hjust = 0),
            legend.position  = "top",
            legend.justification = "left",
            plot.background  = element_rect(fill = "white", colour = NA),
            plot.title       = element_text(face = "bold"),
            plot.caption     = element_text(colour = "grey35", hjust = 0, size = base_size - 1.5)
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
    txt   <- paste0(paste(strwrap(caption, 100), collapse = "
"), "
")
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

a2_plot <- function(d, facet) {
    ggplot(d[reads >= min_reads], aes(offset, length)) +
        annotate("rect", xmin = -0.5, xmax = 2.5, ymin = -Inf, ymax = Inf, fill = "grey92") +
        geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
        geom_point(aes(size = reads, colour = reads), stroke = 0) +
        facet +
        scale_colour_gradientn(colours = ramp, trans = "log10", labels = label_comma(), name = "Reads",
                               breaks = read_breaks) +
        scale_size_area(max_size = 1.6, trans = "log10", labels = label_comma(), name = "Reads",
                        breaks = read_breaks) +
        guides(colour = guide_legend(), size = guide_legend()) +
        scale_x_continuous(breaks = seq(x_range[1], x_range[2], 10), limits = x_range) +
        scale_y_continuous(breaks = seq(15, y_range[2], 5), limits = y_range) +
        labs(x = "Position of the read end relative to the start codon (nt; 0 = first base of the start codon)",
             y = "Footprint length (nt)") +
        theme_fp() +
        theme(legend.position = "right")
}

a2 <- a2_plot(ends[genotype == "WT"], facet_grid(end ~ subunit)) +
    labs(title = "Footprint ends around start codons, wild type")
a2_caption <- paste0(
    "A2. Metagene of footprint ends around annotated start codons, as in Sharma & Anand 2019, Fig. 4A-D: ",
    "5' ends (top) and 3' ends (bottom) of reads in the 30S and 70S fractions of the wild type, by footprint ",
    "length. Point size and colour: reads summed over all CDS windows (", x_range[1], " to +", x_range[2],
    " nt shown); only length x position cells with >= ", min_reads, " reads are drawn. Grey band: the start ",
    "codon (0 to +2). One library per fraction (n = 1). A read in two overlapping windows counts in both.")
save_figure(a2, "A2_metagene_WT", 180, 150, a2_caption)

a2_all <- a2_plot(ends, facet_grid(end + subunit ~ genotype,
                                   labeller = labeller(genotype = as_labeller(genotype_math, label_parsed)))) +
    labs(title = "Footprint ends around start codons, all samples")
a2_all_caption <- paste0(
    "A2 (all samples). As A2, for the three genotypes (columns). Rows: 5' or 3' end, 30S or 70S fraction. ",
    "Cells with < ", min_reads, " reads are not drawn, so the mutants, sequenced less deeply after ncRNA ",
    "removal, show fewer points: compare shapes, not the number of points.")
save_figure(a2_all, "A2_metagene_all_samples", 240, 240, a2_all_caption)
