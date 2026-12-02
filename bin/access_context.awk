# mRNA context to fold for step 17 (accessibility of the sites with RNAplfold).
#
# Usage: awk -v flank=150 -v table=contexts.tsv \
#            -v start_from=-20 \
#            -f access_context.awk genome.fa gene_tss.tsv usd_sites.tsv [tested_genes.tsv] > contexts.fa
#
# Inputs:
#   1. The genome (FASTA; one or more sequences, named as in the annotation).
#   2. gene_tss.tsv (assign_tss.awk): chrom, strand, start codon, TSS distance.
#   3. usd_sites.tsv (step 16): every site and background window, with its
#      offsets (start, end) relative to the first base of the start codon.
#   4. Optional: tested_genes.tsv (step 15, all genotypes): every gene tested
#      for sites, with or without one. They are folded too, from at least
#      `start_from` (first base of the start region), so that the start
#      region of every tested gene can be compared.
#
# For every gene with a window or tested, one sequence: from its TSS (the 5' end of the
# mRNA; at most `flank` nt upstream of the farthest window, so a long or
# polycistronic leader does not add distant structure) to `flank` nt into the
# ORF. `flank` should be at least the RNAplfold window (-W): a window then
# folds with all the structure RNAplfold can see around it.
#
# Output (stdout): FASTA, RNA, 5'->3' on the strand of the gene, named by
#   locus tag (RNAplfold names its output files after it).
# Table (file `table`): locus_tag, offset of the first base, length.

BEGIN {
    FS = OFS = "\t"
    if (flank == "") flank = 150
    if (table == "") table = "contexts.tsv"
    if (start_from == "") start_from = -20
    comp["A"] = "U"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N"
}

{ sub(/\r$/, "") }

# First file: the genome, kept line by line
FILENAME == ARGV[1] {
    if (/^>/) { chrom = substr($1, 2); sub(/ .*/, "", chrom); nl[chrom] = 0; next }
    k = ++nl[chrom]
    gline[chrom, k] = toupper($0)
    if (k == 1) llen[chrom] = length($0)
    next
}

# Second file: genes with a TSS
FILENAME == ARGV[2] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) gc[$i] = i; next }
    l = $gc["locus_tag"]
    gchrom[l] = $gc["chrom"]; gstrand[l] = $gc["strand"]; p0[l] = $gc["start_codon"]
    tssd[l] = $gc["tss_distance"]
    next
}

# Fourth file (optional): genes tested in step 15
ARGV[4] != "" && FILENAME == ARGV[4] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) tc[$i] = i; next }
    # genes with windows keep their context (it already reaches start_from:
    # `flank` nt upstream of the first window, or the TSS)
    if ($tc["locus_tag"] in seen) next
    if (!($tc["locus_tag"] in gchrom)) { missing_tested++; next }
    add($tc["locus_tag"], start_from)
    next
}

# Third file: windows of step 16
FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }

{
    l = $col["locus_tag"]
    if (!(l in gchrom)) { missing++; next }
    add(l, $col["start"] + 0)
}

function add(l, a) {
    if (!(l in lo) || a < lo[l]) lo[l] = a
    if (!(l in seen)) { seen[l] = 1; order[++ng] = l }
}

function genome(c, from, len,    first, last, k, s) {
    if (from < 1) { len += from - 1; from = 1 }
    if (len < 1) return ""
    first = int((from - 1) / llen[c]) + 1
    last = int((from + len - 2) / llen[c]) + 1
    if (last > nl[c]) last = nl[c]
    s = ""
    for (k = first; k <= last; k++) s = s gline[c, k]
    return substr(s, from - (first - 1) * llen[c], len)
}

function region_seq(l, a, b,    s, i, out, c) {
    if (gstrand[l] == "+") {
        s = genome(gchrom[l], p0[l] + 1 + a, b - a + 1)
        gsub(/T/, "U", s)
        return s
    }
    s = genome(gchrom[l], p0[l] + 1 - b, b - a + 1)
    out = ""
    for (i = length(s); i >= 1; i--) {
        c = substr(s, i, 1)
        out = out ((c in comp) ? comp[c] : "N")
    }
    return out
}

END {
    for (k = 1; k <= ng; k++) {
        l = order[k]
        from = -tssd[l]
        if (from < lo[l] - flank) from = lo[l] - flank
        s = region_seq(l, from, flank - 1)
        print ">" l
        print s
        print l, from, length(s) > table
    }
    if (missing) printf "windows of genes without a TSS, skipped: %d\n", missing > "/dev/stderr"
    if (missing_tested) printf "tested genes without a TSS, skipped: %d\n", missing_tested > "/dev/stderr"
}
