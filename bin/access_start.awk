# Accessibility of the start region of each tested gene, and of each site
# against the start region of its own mRNA (step 17b).
#
# Usage: awk -v start_from=-20 -v start_to=14 -v temperature=37 \
#            -v genes_out=start_access.tsv -v sites_out=site_vs_start.tsv \
#            -f access_start.awk contexts.tsv contexts.fa tested_genes.tsv access_sites.tsv \
#            plfold/*_openen > start_summary.tsv
#
# Inputs:
#   1. contexts.tsv (access_context.awk): locus tag, offset of the first base
#      of the folded sequence, length.
#   2. contexts.fa: the folded sequences.
#   3. tested_genes.tsv (step 15): genotype, locus_tag, gene, ..., sites.
#   4. access_sites.tsv (step 17): every site and background window with its
#      class, region, acc and dG_open_gc.
#   5. The RNAplfold -O files, <locus_tag>_openen (-u at least the length of
#      the start region).
#
# Start region: start_from .. start_to from the first base of the start codon
# (about what a 30S covers on the start codon: Shine-Dalgarno and start
# codon), cut at the TSS when the 5'UTR is shorter. Per gene:
#   acc_start          mean probability that each base is unpaired
#   dG_open_start      energy to open the whole region (kcal/mol)
#   dG_open_start_gc   dG_open_start minus its value expected from G+C and
#                      length (least squares over all the folded genes)
# Group of a gene in a genotype: no_site (tested, no site in its 5'UTR), site
# (sites, none a uRBS), uRBS (a uRBS of the 30S-seq rule, not passing the
# FDR) or uRBS_fdr; uRBS_regions: regions of its uRBS (rule).
#
# Between genes: do mRNAs with a uRBS have a less accessible start region?
# Each uRBS group (by the region of the uRBS: a PreStart uRBS lies inside the
# start region, so the FarUTR groups are the clean test) and the site group,
# against the no_site genes, and the uRBS groups against the site genes.
# Within the mRNA: for each window, delta = its value minus the start region
# of its own gene (acc: positive when the site is more open than the start;
# dG_open_gc: negative). FarUTR windows only (PreStart windows overlap the
# start region). Each class against the background windows (Mann-Whitney),
# and each class against 0 (Wilcoxon signed-rank).
# Both tests with the normal approximation, no tie correction.
#
# Outputs: genes_out (one line per genotype and tested gene), sites_out (one
# line per window) and the summary (stdout): genotype, test, group,
# reference, metric, value.

BEGIN {
    FS = OFS = "\t"
    if (start_from == "") start_from = -20
    if (start_to == "") start_to = 14
    if (temperature == "") temperature = 37
    if (genes_out == "") genes_out = "start_access.tsv"
    if (sites_out == "") sites_out = "site_vs_start.tsv"
    kT = 0.0019872 * (temperature + 273.15)
}

{ sub(/\r$/, "") }

# 1. contexts: where the start region falls in each folded sequence
FILENAME == ARGV[1] {
    l = $1; from[l] = $2 + 0
    a = (start_from < from[l]) ? from[l] : start_from
    sa[l] = a; sb[l] = start_to
    for (p = a; p <= start_to; p++) want[l, p, 1] = 1
    want[l, start_to, start_to - a + 1] = 1
    next
}

# 2. folded sequences: G+C of the start region
FILENAME == ARGV[2] {
    if (/^>/) { l = substr($0, 2); next }
    if (!(l in from)) next
    s = substr($0, sa[l] - from[l] + 1, sb[l] - sa[l] + 1)
    slen[l] = length(s); g = gsub(/[GC]/, "", s)
    sgc[l] = slen[l] ? g / slen[l] : 0
    next
}

# 3. genes tested in each genotype
FILENAME == ARGV[3] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) tc[$i] = i; next }
    g = $tc["genotype"]; l = $tc["locus_tag"]
    nt++; tg[nt] = g; tl[nt] = l; gname[l] = $tc["gene"]; tsites[nt] = $tc["sites"] + 0
    genotypes[g] = 1
    next
}

# 4. windows of step 17
FILENAME == ARGV[4] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
    nw++
    wid[nw] = $col["id"]; wg[nw] = $col["genotype"]; wc[nw] = $col["class"]
    wl[nw] = $col["locus_tag"]; wr[nw] = $col["region"]
    wacc[nw] = $col["acc"]; wgc[nw] = $col["dG_open_gc"]
    c = wc[nw]
    if (c == "uRBS" || c == "uRBS_fdr") {
        k = wg[nw] SUBSEP wl[nw]
        if (c == "uRBS_fdr") fdr[k] = 1; else rule[k] = 1
        if (index(uregs[k], wr[nw]) == 0) uregs[k] = (uregs[k] == "") ? wr[nw] : uregs[k] "," wr[nw]
        if (c == "uRBS_fdr") fdr_reg[k, wr[nw]] = 1
        rule_reg[k, wr[nw]] = 1
    }
    next
}

# 5. RNAplfold files
FNR == 1 {
    l = FILENAME; sub(/.*\//, "", l); sub(/_openen$/, "", l)
    if (!(l in from)) { l = ""; nextfile }
    nfiles++
}

/^ *#/ { next }

{
    off = from[l] + $1 - 1
    if (off < sa[l] || off > sb[l]) next
    for (u = 1; u < NF; u++)
        if ((l, off, u) in want) E[l, off, u] = $(u + 1)
}

function median(arr, m,    i, j, t, a) {
    if (m == 0) return "NA"
    for (i = 1; i <= m; i++) a[i] = arr[i]
    for (i = 2; i <= m; i++) for (j = i; j > 1 && a[j] < a[j - 1]; j--) { t = a[j]; a[j] = a[j - 1]; a[j - 1] = t }
    return (m % 2) ? a[(m + 1) / 2] : (a[m / 2] + a[m / 2 + 1]) / 2
}

# erfc, Abramowitz and Stegun 7.1.26 (error < 1.5e-7)
function erfc(x,    t, y) {
    t = 1 / (1 + 0.3275911 * x)
    y = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))))
    return (x * x > 700) ? 0 : y * exp(-x * x)
}

function out(g, test, grp, ref, metric, value) { print g, test, grp, ref, metric, value }

# Mann-Whitney: x (n1) against y (n2); P_lower = P(x < y)
function mw(g, test, grp, ref, name, x, n1, y, n2,    a, b, u, z, pv) {
    u = 0
    for (a = 1; a <= n1; a++)
        for (b = 1; b <= n2; b++) u += (x[a] < y[b]) ? 1 : (x[a] == y[b]) ? 0.5 : 0
    pv = 1
    if (n1 > 0 && n2 > 0) {
        z = (u - n1 * n2 / 2) / sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
        pv = erfc(((z < 0) ? -z : z) / sqrt(2))
    }
    out(g, test, grp, ref, "n_" name, n1)
    out(g, test, grp, ref, "n_" name "_reference", n2)
    out(g, test, grp, ref, "median_" name, fmt(median(x, n1)))
    out(g, test, grp, ref, "median_" name "_reference", fmt(median(y, n2)))
    out(g, test, grp, ref, "P_lower_" name, sprintf("%.3f", (n1 * n2 > 0) ? u / (n1 * n2) : 0.5))
    out(g, test, grp, ref, "mann_whitney_p_" name, sprintf("%.3g", pv))
}

# Wilcoxon signed-rank of x (n) against 0
function signed_rank(g, test, grp, name, x, n,    i, j, m, t, d, r, w, k, z, pv, pos) {
    m = 0; pos = 0
    for (i = 1; i <= n; i++) if (x[i] != 0) { m++; d[m] = (x[i] < 0) ? -x[i] : x[i]; sg[m] = (x[i] > 0); pos += sg[m] }
    # ranks of |x|, ties averaged
    for (i = 1; i <= m; i++) idx[i] = i
    for (i = 2; i <= m; i++) for (j = i; j > 1 && d[idx[j]] < d[idx[j - 1]]; j--) { t = idx[j]; idx[j] = idx[j - 1]; idx[j - 1] = t }
    w = 0
    for (i = 1; i <= m; i = k) {
        for (k = i + 1; k <= m && d[idx[k]] == d[idx[i]]; k++);
        r = (i + k - 1) / 2
        for (j = i; j < k; j++) if (sg[idx[j]]) w += r
    }
    pv = 1
    if (m > 0) {
        z = (w - m * (m + 1) / 4) / sqrt(m * (m + 1) * (2 * m + 1) / 24)
        pv = erfc(((z < 0) ? -z : z) / sqrt(2))
    }
    out(g, test, grp, "zero", "n_" name, n)
    out(g, test, grp, "zero", "median_" name, fmt(median(x, n)))
    out(g, test, grp, "zero", "positive_" name, (m > 0) ? sprintf("%.3f", pos / m) : "NA")
    out(g, test, grp, "zero", "signed_rank_p_" name, sprintf("%.3g", pv))
    delete d; delete sg; delete idx
}

function fmt(v) { return (v == "NA") ? "NA" : sprintf("%.4g", v) }

# Solve the 3x3 system m x = v (Cramer); returns 0 if singular
function solve3(m, v, x,    d, k, t, i) {
    d = det3(m)
    if (d == 0) return 0
    for (k = 1; k <= 3; k++) {
        for (i = 1; i <= 3; i++) { t[i] = m[i, k]; m[i, k] = v[i] }
        x[k] = det3(m) / d
        for (i = 1; i <= 3; i++) m[i, k] = t[i]
    }
    return 1
}
function det3(m) {
    return m[1,1] * (m[2,2] * m[3,3] - m[2,3] * m[3,2]) \
         - m[1,2] * (m[2,1] * m[3,3] - m[2,3] * m[3,1]) \
         + m[1,3] * (m[2,1] * m[3,2] - m[2,2] * m[3,1])
}

# Collect the values of one gene group (between-gene test) into arr; returns n
function collect_genes(g, grp, metric, arr,    i, n) {
    n = 0
    for (i = 1; i <= nt; i++) {
        if (tg[i] != g || !((i, grp) in mo)) continue
        if (!ok[tl[i]]) continue
        arr[++n] = (metric == "acc") ? accS[tl[i]] : resS[tl[i]]
        if (arr[n] == "NA") n--
    }
    return n
}

END {
    if (nfiles == 0) { print "no RNAplfold files read" > "/dev/stderr"; exit 1 }

    # start region of every folded gene
    for (l in from) {
        s = 0; m = 0
        for (p = sa[l]; p <= sb[l]; p++) if ((l, p, 1) in E && E[l, p, 1] != "NA") { s += exp(-E[l, p, 1] / kT); m++ }
        k = sb[l] - sa[l] + 1
        accS[l] = (m > 0) ? s / m : "NA"
        opS[l] = ((l, sb[l], k) in E && E[l, sb[l], k] != "NA") ? E[l, sb[l], k] + 0 : "NA"
        ok[l] = (accS[l] != "NA" && opS[l] != "NA" && (l in sgc))
        if (!ok[l]) { noenergy++; continue }
        x1 = sgc[l]; x2 = k; yv = opS[l]
        S[1, 1]++; S[1, 2] += x1; S[1, 3] += x2; S[2, 2] += x1 * x1; S[2, 3] += x1 * x2; S[3, 3] += x2 * x2
        V[1] += yv; V[2] += x1 * yv; V[3] += x2 * yv
    }
    for (a = 1; a <= 3; a++) { vv[a] = V[a]; for (b = a; b <= 3; b++) mm[a, b] = mm[b, a] = S[a, b] }
    # a single start length (no 5'UTR shorter than -start_from) leaves the length column singular
    fitted = solve3(mm, vv, bb)
    if (!fitted && S[1, 1] > 1) {
        d = S[1, 1] * S[2, 2] - S[1, 2] * S[1, 2]
        if (d != 0) { bb[2] = (S[1, 1] * V[2] - S[1, 2] * V[1]) / d; bb[1] = (V[1] - bb[2] * S[1, 2]) / S[1, 1]; bb[3] = 0; fitted = 1 }
    }
    for (l in from) resS[l] = (ok[l] && fitted) ? opS[l] - (bb[1] + bb[2] * sgc[l] + bb[3] * (sb[l] - sa[l] + 1)) : "NA"

    print "genotype", "test", "group", "reference", "metric", "value"
    out("all", "fit", "all", "-", "fit_dG_open_start", sprintf("%.3f + %.3f*gc + %.4f*length", bb[1], bb[2], bb[3]))
    out("all", "fit", "all", "-", "genes_without_energy", noenergy + 0)

    # genes: group in each genotype
    print "genotype", "locus_tag", "gene", "group", "uRBS_regions", "start_first", "start_last",
          "gc_start", "acc_start", "dG_open_start", "dG_open_start_gc" > genes_out
    for (i = 1; i <= nt; i++) {
        g = tg[i]; l = tl[i]; k = g SUBSEP l
        grp = (k in fdr) ? "uRBS_fdr" : (k in rule) ? "uRBS" : (tsites[i] > 0) ? "site" : "no_site"
        if (grp == "no_site") mo[i, "no_site"] = 1
        if (grp == "site") mo[i, "site"] = 1
        if ((k, "FarUTR") in rule_reg) mo[i, "uRBS_FarUTR"] = 1
        if ((k, "PreStart") in rule_reg) mo[i, "uRBS_PreStart"] = 1
        if ((k, "FarUTR") in fdr_reg) mo[i, "uRBS_fdr_FarUTR"] = 1
        if ((k, "PreStart") in fdr_reg) mo[i, "uRBS_fdr_PreStart"] = 1
        if (!(l in from)) { nofold++; continue }
        print g, l, gname[l], grp, (uregs[k] == "") ? "-" : uregs[k], sa[l], sb[l], sprintf("%.3f", sgc[l]),
              (accS[l] == "NA") ? "NA" : sprintf("%.4f", accS[l]), (opS[l] == "NA") ? "NA" : sprintf("%.2f", opS[l]),
              (resS[l] == "NA") ? "NA" : sprintf("%.2f", resS[l]) > genes_out
    }
    out("all", "fit", "all", "-", "tested_genes_not_folded", nofold + 0)

    # between genes
    ngrp = split("site uRBS_FarUTR uRBS_PreStart uRBS_fdr_FarUTR uRBS_fdr_PreStart", grps, " ")
    for (g in genotypes) {
        for (j = 1; j <= ngrp; j++) {
            for (r = 1; r <= 2; r++) {
                ref = (r == 1) ? "no_site" : "site"
                if (grps[j] == ref) continue
                for (t = 1; t <= 2; t++) {
                    metric = (t == 1) ? "acc" : "dG_open_gc"
                    delete x; delete y
                    n1 = collect_genes(g, grps[j], metric, x)
                    n2 = collect_genes(g, ref, metric, y)
                    mw(g, "between_genes", grps[j], ref, metric "_start", x, n1, y, n2)
                }
            }
        }
    }

    # within the mRNA: each window against the start region of its gene
    print "id", "genotype", "class", "locus_tag", "region", "acc", "acc_start", "delta_acc",
          "dG_open_gc", "dG_open_start_gc", "delta_dG_open_gc" > sites_out
    for (i = 1; i <= nw; i++) {
        l = wl[i]
        if (!(l in ok) || !ok[l]) continue
        da = (wacc[i] == "NA") ? "NA" : wacc[i] - accS[l]
        dd = (wgc[i] == "NA" || resS[l] == "NA") ? "NA" : wgc[i] - resS[l]
        print wid[i], wg[i], wc[i], l, wr[i], wacc[i], sprintf("%.4f", accS[l]), (da == "NA") ? "NA" : sprintf("%.4f", da),
              wgc[i], (resS[l] == "NA") ? "NA" : sprintf("%.2f", resS[l]), (dd == "NA") ? "NA" : sprintf("%.2f", dd) > sites_out
        if (wr[i] != "FarUTR") continue
        # classes: uRBS_fdr, uRBS (rule, with or without FDR), site, background
        cl[1] = wc[i]; ncl = 1
        if (wc[i] == "uRBS_fdr") { cl[2] = "uRBS"; ncl = 2 }
        for (c = 1; c <= ncl; c++) {
            kk = wg[i] SUBSEP cl[c]
            if (da != "NA") { q = ++nA[kk]; DA[kk, q] = da }
            if (dd != "NA") { q = ++nD[kk]; DD[kk, q] = dd }
        }
    }
    for (g in genotypes) {
        for (c = 1; c <= 4; c++) {
            cls = (c == 1) ? "uRBS_fdr" : (c == 2) ? "uRBS" : (c == 3) ? "site" : "background"
            kk = g SUBSEP cls; bk = g SUBSEP "background"
            for (t = 1; t <= 2; t++) {
                name = (t == 1) ? "delta_acc" : "delta_dG_open_gc"
                delete x; delete y
                n1 = (t == 1) ? nA[kk] + 0 : nD[kk] + 0
                n2 = (t == 1) ? nA[bk] + 0 : nD[bk] + 0
                for (a = 1; a <= n1; a++) x[a] = (t == 1) ? DA[kk, a] : DD[kk, a]
                for (b = 1; b <= n2; b++) y[b] = (t == 1) ? DA[bk, b] : DD[bk, b]
                signed_rank(g, "within_mRNA_FarUTR", cls, name, x, n1)
                if (cls != "background") mw(g, "within_mRNA_FarUTR", cls, "background", name, x, n1, y, n2)
            }
        }
    }
}
