# Upstream 30S binding sites (uRBS) of one genotype (step 15).
#
# Usage:
#   { zcat 30S.reads_at_starts.tsv.gz | sed 's/^/30S\t/'
#     zcat 70S.reads_at_starts.tsv.gz | sed 's/^/70S\t/'; } \
#   | awk -v genotype=WT -v lib30=2064111 -v lib70=1668899 \
#         -v min_start=10 -v min_site=10 -v min_ratio=5 -v peak_fraction=0.1 \
#         -v site_min=15 -v site_max=45 -v pseudocount=1 \
#         -v permutations=100 -v seed=1 \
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
# Empirical FDR (permutations > 0): peaks, sites and calls are repeated on
# permuted upstream reads of each tested gene, `permutations` times under each
# of two null models; Start reads, depths and thresholds stay as they are.
#   position    each upstream read keeps its fraction and length and gets a 3'
#               end drawn uniformly in the 5'UTR (-utr_length..+1): no site
#               anywhere. Tests the clustering of the 30S reads.
#   label       the upstream reads of the gene keep their positions and the
#               30S/70S labels are shuffled among them (same 30S and 70S
#               totals). Tests the 30S enrichment against positional bias
#               shared by both fractions.
# Per-gene test of each site with >= min_site 30S reads: p is the fraction of
# the gene's own permutations whose best null site (>= min_site 30S reads)
# reaches the site, (exceed + 1) / (permutations + 1): in 30S reads under
# position, in 30S/70S under label. The best site of the gene is used, so the
# several sites of one UTR are covered. q: Benjamini-Hochberg over those sites.
# uRBS_fdr: uRBS with q_position <= fdr_alpha. The label test is a diagnostic
# only: 70S reads are sparse in 5'UTRs, so a few 30S reads without 70S give a
# high ratio anywhere in the UTR and the test has almost no power (02/12/2026:
# no site passes in any genotype).
# The summary also gives the rule's own FDR: mean number of uRBS called on
# permuted reads (all genes together) / uRBS called (rule_fdr_*).
#
# Output (stdout): one line per site. Summary (stderr): genotype<TAB>metric<TAB>value.
# Genes tested (file `tested_file`, if given): genotype, locus_tag, gene,
# utr_length, start_30S, sites (sites found in its 5'UTR, 0 for none). Step
# 17 uses it to compare the start region of genes with and without sites.

BEGIN {
    FS = OFS = "\t"
    if (permutations == "") permutations = 0
    if (seed == "") seed = 1
    if (fdr_alpha == "") fdr_alpha = 0.05
    srand(seed)
    nnull = split("position label", null_names, " ")
    header = "genotype\tlocus_tag\tgene\tstrand\tstart_codon\ttss\tutr_length\tsite_start\tsite_end\tpeak\tpeak_coverage\treads_30S\treads_70S\tstart_30S\trpm_30S\trpm_70S\tratio_30S_70S\tratio_site_start\tregion\tuRBS\tp_position\tq_position\tp_label\tq_label\tuRBS_fdr"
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
    if (e3 < -utr[locus] || e5 > 2) next
    # keep the upstream reads of the gene: fraction, 5' end and 3' end
    k = ++nreads[locus]
    rf[locus, k] = f; r5[locus, k] = e5; r3[locus, k] = e3
}

# Coverage of the 30S reads and read midpoints per fraction, for one gene.
# mode "" = the reads as they are; "position" or "label" = one permutation.
function build(locus, mode,    lo, n, k, n30, i, j, t, f, e5, e3, len, a, b, x, c, mid, lab) {
    delete cov; delete m30; delete m70; delete diff
    lo = -utr[locus]
    n = nreads[locus] + 0
    if (mode == "label") {
        n30 = 0
        for (k = 1; k <= n; k++) { lab[k] = rf[locus, k]; if (lab[k] == "30S") n30++ }
        # the first n30 of a random order become 30S
        for (k = 1; k <= n; k++) idx[k] = k
        for (i = n; i > 1; i--) { j = 1 + int(rand() * i); t = idx[i]; idx[i] = idx[j]; idx[j] = t }
        for (k = 1; k <= n; k++) lab[idx[k]] = (k <= n30) ? "30S" : "70S"
    }
    for (k = 1; k <= n; k++) {
        f = (mode == "label") ? lab[k] : rf[locus, k]
        e5 = r5[locus, k]; e3 = r3[locus, k]
        if (mode == "position") {
            len = e3 - e5
            e3 = lo + int(rand() * (2 - lo))   # lo..+1
            e5 = e3 - len
        }
        mid = e5 + int((e3 - e5) / 2)
        if (f == "30S") {
            m30[mid]++
            a = (e5 < lo) ? lo : e5
            b = (e3 > 2) ? 2 : e3
            diff[a]++; diff[b + 1]--
        }
        else m70[mid]++
    }
    c = 0
    for (x = lo; x <= 2; x++) { c += diff[x]; cov[x] = c }
}

# Peaks, sites and calls of one gene from the arrays of build().
# Observed (emit = 1): stores the output lines. Null (emit = 0): counts the
# uRBS of null model `mode` and keeps their scores.
function call_sites(locus, emit, mode,    s30, lo, np, ns, i, j, t, x, h, inside, bl, br, l, r, m, n30, n70, rpm30, rpm70, ratio, rs, reg, ok, px, ph, sl, sr) {
    s30 = start["30S", locus] + 0
    lo = -utr[locus]
    null_max30 = 0; null_maxratio = 0

    # peaks, highest first
    np = 0
    for (x = lo; x <= 2; x++) {
        c = cov[x]
        if (c < 1 || c < peak_fraction * s30) continue
        left = (x > lo) ? cov[x - 1] : -1
        right = (x < 2) ? cov[x + 1] : -1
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
        while (l > bl && cov[l - 1] >= h / 2) l--
        while (r < br && cov[r + 1] >= h / 2) r++
        while (r - l + 1 < site_min) {
            if (l > bl) l--
            if (r - l + 1 < site_min && r < br) r++
        }
        while (r - l + 1 > site_max) {
            if (x - l > r - x) l++; else r--
        }
        ns++; sl[ns] = l; sr[ns] = r

        n30 = 0; n70 = 0
        for (m = l; m <= r; m++) { n30 += m30[m]; n70 += m70[m] }
        ratio = ((n30 + pseudocount) / lib30) / ((n70 + pseudocount) / lib70)
        rs = n30 / s30
        ok = (n30 >= min_site && n30 >= s30 && ratio >= min_ratio) ? "yes" : "no"
        if (!emit) {
            if (ok == "yes") nnull_calls[mode]++
            if (n30 >= min_site) {
                if (n30 > null_max30) null_max30 = n30
                if (ratio > null_maxratio) null_maxratio = ratio
            }
            continue
        }
        site_n30[n_sites + 1] = n30; site_ratio[n_sites + 1] = ratio
        site_locus[n_sites + 1] = locus; site_region[n_sites + 1] = (r <= -20) ? "FarUTR" : "PreStart"
        rpm30 = n30 / lib30 * 1e6
        rpm70 = n70 / lib70 * 1e6
        reg = (r <= -20) ? "FarUTR" : "PreStart"
        n_sites++
        line[n_sites] = sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%s\t%s",
            genotype, locus, gname[locus], strand[locus], p0[locus], tss[locus], utr[locus],
            l, r, x, h, n30, n70, s30, rpm30, rpm70, ratio, rs, reg, ok)
        called[n_sites] = (ok == "yes")
        if (ok == "yes") { n_urbs++; n_reg[reg]++; has[locus] = 1 }
    }
}

END {
    if (tested_file != "") print "genotype", "locus_tag", "gene", "utr_length", "start_30S", "sites" > tested_file
    for (locus in utr) {
        n_tss++
        if (start["30S", locus] + 0 < min_start) continue
        n_tested++
        tested[n_tested] = locus
        first_site[n_tested] = n_sites + 1
        build(locus, "")
        call_sites(locus, 1, "")
        last_site[n_tested] = n_sites
        if (tested_file != "")
            print genotype, locus, gname[locus], utr[locus], start["30S", locus] + 0, n_sites - first_site[n_tested] + 1 > tested_file
    }

    # permutations: rule-level null calls, and the per-gene test of each site
    for (p = 1; p <= permutations; p++)
        for (u = 1; u <= nnull; u++) {
            mode = null_names[u]
            for (g = 1; g <= n_tested; g++) {
                build(tested[g], mode)
                call_sites(tested[g], 0, mode)
                for (i = first_site[g]; i <= last_site[g]; i++) {
                    if (mode == "position" && null_max30 >= site_n30[i]) exceed[mode, i]++
                    if (mode == "label" && null_maxratio >= site_ratio[i]) exceed[mode, i]++
                }
            }
        }

    # per-gene p-values; Benjamini-Hochberg over the sites with >= min_site 30S reads
    for (u = 1; u <= nnull && permutations > 0; u++) {
        mode = null_names[u]
        m = 0
        for (i = 1; i <= n_sites; i++) {
            pval[mode, i] = (exceed[mode, i] + 1) / (permutations + 1)
            if (site_n30[i] >= min_site) m++
        }
        for (i = 1; i <= n_sites; i++) {
            if (site_n30[i] < min_site) continue
            rank = 0
            for (j = 1; j <= n_sites; j++) if (site_n30[j] >= min_site && pval[mode, j] <= pval[mode, i]) rank++
            bh[i] = pval[mode, i] * m / rank
        }
        for (i = 1; i <= n_sites; i++) {
            if (site_n30[i] < min_site) continue
            q = bh[i]
            for (j = 1; j <= n_sites; j++) if (site_n30[j] >= min_site && pval[mode, j] >= pval[mode, i] && bh[j] < q) q = bh[j]
            qval[mode, i] = (q > 1) ? 1 : q
        }
        n_bh[mode] = m
    }

    print header
    for (i = 1; i <= n_sites; i++) {
        if (permutations > 0 && site_n30[i] >= min_site) {
            pp = sprintf("%.4f", pval["position", i]); qp = sprintf("%.4f", qval["position", i])
            pl = sprintf("%.4f", pval["label", i]);    ql = sprintf("%.4f", qval["label", i])
            sig = (called[i] && qval["position", i] <= fdr_alpha) ? "yes" : "no"
        }
        else { pp = qp = pl = ql = "NA"; sig = (permutations > 0) ? "no" : "NA" }
        print line[i], pp, qp, pl, ql, sig
        if (sig == "yes") { n_sig++; n_sig_reg[site_region[i]]++; has_sig[site_locus[i]] = 1 }
        if (permutations > 0 && called[i] && qval["position", i] <= fdr_alpha) n_sig_pos++
        if (permutations > 0 && called[i] && qval["label", i] <= fdr_alpha) n_sig_lab++
    }

    for (k in has) n_genes++
    for (k in has_sig) n_genes_sig++
    printf "%s\tgenes_with_tss\t%d\n", genotype, n_tss > "/dev/stderr"
    printf "%s\tgenes_tested\t%d\n", genotype, n_tested > "/dev/stderr"
    printf "%s\tsites\t%d\n", genotype, n_sites > "/dev/stderr"
    printf "%s\turbs\t%d\n", genotype, n_urbs > "/dev/stderr"
    printf "%s\turbs_FarUTR\t%d\n", genotype, n_reg["FarUTR"] > "/dev/stderr"
    printf "%s\turbs_PreStart\t%d\n", genotype, n_reg["PreStart"] > "/dev/stderr"
    printf "%s\tgenes_with_urbs\t%d\n", genotype, n_genes > "/dev/stderr"
    if (permutations > 0) {
        printf "%s\tpermutations\t%d\n", genotype, permutations > "/dev/stderr"
        for (u = 1; u <= nnull; u++) {
            mode = null_names[u]
            mean = nnull_calls[mode] / permutations
            printf "%s\trule_null_%s_urbs_mean\t%.2f\n", genotype, mode, mean > "/dev/stderr"
            fdr_all = (n_urbs > 0) ? mean / n_urbs : 0
            printf "%s\trule_fdr_%s\t%.4f\n", genotype, mode, fdr_all > "/dev/stderr"
        }
        printf "%s\tsites_tested_per_gene\t%d\n", genotype, n_bh["position"] > "/dev/stderr"
        printf "%s\turbs_q_position\t%d\n", genotype, n_sig_pos > "/dev/stderr"
        printf "%s\turbs_q_label\t%d\n", genotype, n_sig_lab > "/dev/stderr"
        printf "%s\turbs_fdr\t%d\n", genotype, n_sig > "/dev/stderr"
        printf "%s\turbs_fdr_FarUTR\t%d\n", genotype, n_sig_reg["FarUTR"] > "/dev/stderr"
        printf "%s\turbs_fdr_PreStart\t%d\n", genotype, n_sig_reg["PreStart"] > "/dev/stderr"
        printf "%s\tgenes_with_urbs_fdr\t%d\n", genotype, n_genes_sig > "/dev/stderr"
    }
}
