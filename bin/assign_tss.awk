# 5' region of each gene, from its transcription start sites (step 15).
#
# Usage: awk -v confidence=Strong,Confirmed -v utr_max=400 \
#            -f assign_tss.awk tss.gff3 annotation.gff start_windows.bed > gene_tss.tsv
#
# Inputs:
#   1. TSS in GFF3 (RegulonDB PromoterSet.gff3: type transcription_start_site,
#      attributes name= and Confidence=).
#   2. The genome annotation (GFF3): its CDS bound the 5' regions.
#   3. The start windows of step 14 (start_windows.awk, 7 columns).
#
# TSS: of the TSS on the gene's strand upstream of its start codon and at most
# utr_max nt away, with a confidence level listed, the FARTHEST one: the
# longest 5'UTR among the confirmed transcripts, where upstream sites can be
# (focA: focAp3 at 348 nt carries the -213 site of the 30S-seq preprint; the
# closest TSS, focAp1, gives 27 nt).
# 5' region: from that TSS to the start codon, but cut at the end of any other
# CDS on the same strand in between (genes inside operons): the region then
# starts after that CDS, and `cut_by` names it.
# Genes without a TSS are left out: their 5'UTR is unknown.
#
# Output: locus_tag gene chrom strand start_codon tss tss_distance utr_length
#         tss_name confidence cut_by
#   start_codon, tss: 0-based genome positions. tss_distance: nt from the TSS
#   to the start codon. utr_length: length of the 5' region tested (after the
#   cut). Summary on stderr.

BEGIN {
    FS = OFS = "\t"
    n = split(confidence, c, ",")
    for (i = 1; i <= n; i++) want[c[i]] = 1
    print "locus_tag", "gene", "chrom", "strand", "start_codon", "tss", "tss_distance",
          "utr_length", "tss_name", "confidence", "cut_by"
}

function attr(s, key,    a, i, m) {
    m = split(s, a, ";")
    for (i = 1; i <= m; i++) {
        sub(/^ +/, "", a[i])
        if (index(a[i], key "=") == 1) return substr(a[i], length(key) + 2)
    }
    return ""
}

{ sub(/\r$/, "") }

FNR == 1 { file++ }

# 1. TSS
file == 1 {
    if (/^#/ || $3 != "transcription_start_site") next
    # promoters without a mapped TSS come with position 0: skip them
    if ($4 < 1) { nopos++; next }
    conf = attr($9, "Confidence")
    if (!(conf in want)) next
    k = $1 SUBSEP $7
    ntss[k]++
    tpos[k, ntss[k]] = $4 - 1
    tname[k, ntss[k]] = attr($9, "name")
    tconf[k, ntss[k]] = conf
    kept++
    next
}

# 2. CDS of the annotation (0-based, half-open), one per ID
file == 2 {
    if (/^#/ || $3 != "CDS") next
    id = attr($9, "ID")
    if (id in seen) next
    seen[id] = 1
    k = $1 SUBSEP $7
    ncds[k]++
    cs[k, ncds[k]] = $4 - 1
    ce[k, ncds[k]] = $5
    cg[k, ncds[k]] = attr($9, "gene")
    next
}

# 3. Start windows (chrom, start, end, gene, start codon, strand, locus_tag)
{
    genes++
    k = $1 SUBSEP $6
    p0 = $5
    best = -1
    for (i = 1; i <= ntss[k]; i++) {
        d = ($6 == "+") ? p0 - tpos[k, i] : tpos[k, i] - p0
        if (d >= 0 && d <= utr_max && d > best) { best = d; bi = i }
    }
    if (best < 0) next
    t = tpos[k, bi]

    # closest CDS end between the TSS and the start codon, on the same strand
    len = best; cut = "-"
    for (i = 1; i <= ncds[k]; i++) {
        # another CDS that starts upstream of the start codon and ends past the
        # TSS; one overlapping the start codon leaves no 5' region (0)
        if ($6 == "+") {
            if (cs[k, i] < p0 && ce[k, i] > t) {
                l = p0 - ce[k, i]
                if (l < 0) l = 0
                if (l < len) { len = l; cut = cg[k, i] }
            }
        }
        else {
            if (ce[k, i] > p0 + 1 && cs[k, i] <= t) {
                l = cs[k, i] - p0 - 1
                if (l < 0) l = 0
                if (l < len) { len = l; cut = cg[k, i] }
            }
        }
    }
    print $7, $4, $1, $6, p0, t, best, len, tname[k, bi], tconf[k, bi], cut
    assigned++
    if (cut != "-") ncut++
}

END {
    printf "TSS without a position, skipped: %d\n", nopos > "/dev/stderr"
    printf "TSS kept (confidence %s): %d\ngenes: %d\ngenes with a TSS within %d nt: %d\n  of which cut by an upstream CDS: %d\n",
        confidence, kept, genes, utr_max, assigned, ncut > "/dev/stderr"
}
