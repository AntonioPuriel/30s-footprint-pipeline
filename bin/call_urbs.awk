# Upstream 30S binding sites (uRBS) of one genotype (step 15).
#
# Usage:
#   { zcat 30S.reads_at_starts.tsv.gz | sed 's/^/30S\t/'
#     zcat 70S.reads_at_starts.tsv.gz | sed 's/^/70S\t/'; } \
#   | awk -v genotype=WT -v lib30=2064111 -v lib70=1668899 \
#         -v min_start=10 -v min_site=10 -v min_ratio=5 -v peak_fraction=0.1 \
#         -v site_min=15 -v site_max=45 -v pseudocount=1 \
#         -f call_urbs.awk gene_tss.tsv - > sites.tsv
#
# First input: gene_tss.tsv (assign_tss.awk). Second input: the per-read
# tables of step 14 (read_table.awk) of the 30S and the 70S library of the
# genotype, each line led by its fraction: fraction, sample, locus_tag, gene,
# end5, end3, length, region. Offsets are relative to the first base of the
# start codon, negative upstream.
#
# Following the 30S-seq preprint (Jagodnik et al. 2025):
#   5'UTR       the 5' region of assign_tss.awk (utr_length nt) to +2.
#   Start       reads that contain the whole start codon (region Start of step 14).
#   peaks       local maxima of the 30S coverage in the 5'UTR, built only from
#               upstream reads (regions FarUTR and PreStart, so that the start
#               peak does not count as a site), at least peak_fraction of the
#               Start reads of the gene.
#   site        positions around a peak with at least half its coverage, then
#               widened or trimmed to site_min..site_max nt. Peaks are taken
#               highest first and sites do not overlap: a peak inside a site, or
#               without site_min nt of room between sites, is dropped.
#   site reads  upstream reads whose midpoint falls in the site.
#   uRBS        30S site reads >= 30S Start reads of the same gene, and
#               30S/70S >= min_ratio (each in reads per million aligned reads,
#               pseudocount reads added), and >= min_site 30S site reads.
#   region      FarUTR if the 3' end of the site is at -20 or upstream, else PreStart.
# Only genes with >= min_start 30S Start reads are tested.
#
# Output (stdout): one line per site. Summary (stderr): metric<TAB>value.

BEGIN {
    FS = OFS = "\t"
    print "genotype", "locus_tag", "gene", "strand", "start_codon", "tss", "utr_length",
          "site_start", "site_end", "peak", "peak_coverage", "reads_30S", "reads_70S",
          "start_30S", "rpm_30S", "rpm_70S", "ratio_30S_70S", "ratio_site_start", "region", "uRBS"
}

# First file: genes with a TSS
FNR == NR {
    if (FNR == 1) next
    utr[$1] = $8; gname[$1] = $2; strand[$1] = $4; p0[$1] = $5; tss[$1] = $6
    next
}

# Header lines of the read tables
$2 == "sample" { next }

{
    f = $1; locus = $3
    if (!(locus in utr)) next
    e5 = $5; e3 = $6; region = $8
    if (region == "Start") { start[f, locus]++; next }
    if (region != "FarUTR" && region != "PreStart") next
    lo = -utr[locus]
    if (e3 < lo || e5 > 2) next
    mid = e5 + int((e3 - e5) / 2)
    nmid[f, locus, mid]++
    if (f != "30S") next
    a = (e5 < lo) ? lo : e5
    b = (e3 > 2) ? 2 : e3
    for (x = a; x <= b; x++) cov[locus, x]++
}

END {
    for (locus in utr) {
        n_tss++
        s30 = start["30S", locus] + 0
        if (s30 < min_start) continue
        n_tested++
        lo = -utr[locus]

        # peaks, highest first
        np = 0
        for (x = lo; x <= 2; x++) {
            c = cov[locus, x] + 0
            if (c < 1 || c < peak_fraction * s30) continue
            left = (x > lo) ? cov[locus, x - 1] + 0 : -1
            right = (x < 2) ? cov[locus, x + 1] + 0 : -1
            if (c > left && c >= right) { np++; px[np] = x; ph[np] = c }
        }
        for (i = 2; i <= np; i++) {
            for (j = i; j > 1 && ph[j] > ph[j - 1]; j--) {
                t = ph[j]; ph[j] = ph[j - 1]; ph[j - 1] = t
                t = px[j]; px[j] = px[j - 1]; px[j - 1] = t
            }
        }

        ns = 0
        for (i = 1; i <= np; i++) {
            x = px[i]; h = ph[i]
            inside = 0
            for (j = 1; j <= ns; j++) if (x >= sl[j] && x <= sr[j]) inside = 1
            if (inside) continue
            # room for this site: the 5' region minus the sites already taken
            bl = lo; br = 2
            for (j = 1; j <= ns; j++) {
                if (sr[j] < x && sr[j] + 1 > bl) bl = sr[j] + 1
                if (sl[j] > x && sl[j] - 1 < br) br = sl[j] - 1
            }
            if (br - bl + 1 < site_min) continue
            l = x; r = x
            while (l > bl && cov[locus, l - 1] + 0 >= h / 2) l--
            while (r < br && cov[locus, r + 1] + 0 >= h / 2) r++
            while (r - l + 1 < site_min) {
                if (l > bl) l--
                if (r - l + 1 < site_min && r < br) r++
            }
            while (r - l + 1 > site_max) {
                if (x - l > r - x) l++; else r--
            }
            ns++; sl[ns] = l; sr[ns] = r

            n30 = 0; n70 = 0
            for (m = l; m <= r; m++) { n30 += nmid["30S", locus, m]; n70 += nmid["70S", locus, m] }
            rpm30 = n30 / lib30 * 1e6
            rpm70 = n70 / lib70 * 1e6
            ratio = ((n30 + pseudocount) / lib30) / ((n70 + pseudocount) / lib70)
            rs = n30 / s30
            reg = (r <= -20) ? "FarUTR" : "PreStart"
            ok = (n30 >= min_site && n30 >= s30 && ratio >= min_ratio) ? "yes" : "no"
            printf "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%s\t%s\n",
                genotype, locus, gname[locus], strand[locus], p0[locus], tss[locus], utr[locus],
                l, r, x, h, n30, n70, s30, rpm30, rpm70, ratio, rs, reg, ok
            n_sites++
            if (ok == "yes") { n_urbs++; n_reg[reg]++; has[locus] = 1 }
        }
        delete sl; delete sr
    }
    for (k in has) n_genes++
    printf "%s\tgenes_with_tss\t%d\n", genotype, n_tss > "/dev/stderr"
    printf "%s\tgenes_tested\t%d\n", genotype, n_tested > "/dev/stderr"
    printf "%s\tsites\t%d\n", genotype, n_sites > "/dev/stderr"
    printf "%s\turbs\t%d\n", genotype, n_urbs > "/dev/stderr"
    printf "%s\turbs_FarUTR\t%d\n", genotype, n_reg["FarUTR"] > "/dev/stderr"
    printf "%s\turbs_PreStart\t%d\n", genotype, n_reg["PreStart"] > "/dev/stderr"
    printf "%s\tgenes_with_urbs\t%d\n", genotype, n_genes > "/dev/stderr"
}
