# Sequences of the step 15 sites and of matched background windows (step 16).
#
# Usage: awk -v background=10 -v seed=1 \
#            -f usd_windows.awk genome.fa gene_tss.tsv urbs_sites.tsv > windows.tsv
#
# Inputs:
#   1. The genome (FASTA; one or more sequences, named as in the annotation).
#   2. gene_tss.tsv (assign_tss.awk): chrom, strand and start codon of each gene.
#   3. urbs_sites.tsv (call_urbs.awk, all genotypes): every site tested.
# Offsets are relative to the first base of the start codon (0-based genome
# position `start_codon`), negative upstream, on the strand of the gene.
#
# Classes of the sites:
#   uRBS_fdr     uRBS that pass the empirical FDR (uRBS_fdr = yes)
#   uRBS         uRBS of the 30S-seq rule that do not pass it
#   site         sites tested that are not uRBS
#   background   for each site, `background` windows of the same length and
#                region drawn from the 5' regions of the genes tested in the
#                same genotype, not overlapping any of their sites. Region:
#                FarUTR if the window ends at -20 or upstream, else PreStart
#                (as in call_urbs.awk).
#
# Output (stdout): id genotype class locus_tag gene region start end sequence
#   sequence: RNA, 5'->3' on the strand of the gene.
# Summary (stderr): genotype<TAB>metric<TAB>value.

BEGIN {
    FS = OFS = "\t"
    if (background == "") background = 10
    if (seed == "") seed = 1
    srand(seed)
    comp["A"] = "U"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N"
}

# Windows line ends
{ sub(/\r$/, "") }

# First file: the genome, kept line by line (joining 4.6 Mb in one string,
# line after line, takes minutes)
FILENAME == ARGV[1] {
    if (/^>/) { chrom = substr($1, 2); sub(/ .*/, "", chrom); nl[chrom] = 0; next }
    k = ++nl[chrom]
    gline[chrom, k] = toupper($0)
    if (k == 1) llen[chrom] = length($0)
    next
}

# Second file: genes with a TSS
FILENAME == ARGV[2] {
    if (FNR == 1) next
    gchrom[$1] = $3; gstrand[$1] = $4; p0[$1] = $5; utr[$1] = $8
    next
}

# Third file: sites of step 15
FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }

{
    g = $col["genotype"]; l = $col["locus_tag"]
    if (!(l in gchrom)) next
    n++
    sg[n] = g; sl[n] = l; sgene[n] = $col["gene"]
    ss[n] = $col["site_start"]; se[n] = $col["site_end"]; sreg[n] = $col["region"]
    if ($col["uRBS_fdr"] == "yes")   scls[n] = "uRBS_fdr"
    else if ($col["uRBS"] == "yes")  scls[n] = "uRBS"
    else                             scls[n] = "site"
    # genes tested per genotype, and the sites of each one
    if (!((g, l) in ngs)) { ng[g]++; gene_of[g, ng[g]] = l }
    k = ++ngs[g, l]; gs_s[g, l, k] = ss[n]; gs_e[g, l, k] = se[n]
}

# Genome bases from 1-based position `from`, `len` of them (all FASTA lines of
# a sequence but the last have the same length)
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

# RNA sequence of offsets a..b of a gene, on its strand
function region_seq(l, a, b,    s, i, out, c) {
    if (gstrand[l] == "+")
        return rna(genome(gchrom[l], p0[l] + 1 + a, b - a + 1))
    s = genome(gchrom[l], p0[l] + 1 - b, b - a + 1)
    out = ""
    for (i = length(s); i >= 1; i--) {
        c = substr(s, i, 1)
        out = out ((c in comp) ? comp[c] : "N")
    }
    return out
}

function rna(s) { gsub(/T/, "U", s); return s }

function overlaps(g, l, a, b,    k) {
    for (k = 1; k <= ngs[g, l]; k++)
        if (a <= gs_e[g, l, k] && b >= gs_s[g, l, k]) return 1
    return 0
}

END {
    for (i = 1; i <= n; i++) {
        id = sg[i] "_" sl[i] "_" ss[i]
        print id, sg[i], scls[i], sl[i], sgene[i], sreg[i], ss[i], se[i], region_seq(sl[i], ss[i], se[i])
        count[sg[i], scls[i]]++
        genotypes[sg[i]] = 1

        # matched background: same length and region, other places of the tested 5' regions
        len = se[i] - ss[i] + 1
        got = 0
        for (try = 1; try <= 200 * background && got < background; try++) {
            l = gene_of[sg[i], 1 + int(rand() * ng[sg[i]])]
            lo = -utr[l]
            if (sreg[i] == "FarUTR") { hi_end = -20; lo_end = lo + len - 1 }
            else                     { hi_end = 2;   lo_end = (lo + len - 1 > -19) ? lo + len - 1 : -19 }
            if (lo_end > hi_end) continue
            b = lo_end + int(rand() * (hi_end - lo_end + 1))
            a = b - len + 1
            if (overlaps(sg[i], l, a, b)) continue
            got++
            print id "_bg" got, sg[i], "background", l, "-", sreg[i], a, b, region_seq(l, a, b)
            count[sg[i], "background"]++
        }
        if (got < background) short[sg[i]]++
    }
    for (g in genotypes) {
        printf "%s\twindows_uRBS_fdr\t%d\n", g, count[g, "uRBS_fdr"] > "/dev/stderr"
        printf "%s\twindows_uRBS\t%d\n", g, count[g, "uRBS"] > "/dev/stderr"
        printf "%s\twindows_site\t%d\n", g, count[g, "site"] > "/dev/stderr"
        printf "%s\twindows_background\t%d\n", g, count[g, "background"] > "/dev/stderr"
        printf "%s\tsites_short_of_background\t%d\n", g, short[g] > "/dev/stderr"
    }
}
