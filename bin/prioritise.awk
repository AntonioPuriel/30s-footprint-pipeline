# Ranked candidate list (step 20): every uRBS of step 15 with the evidence of
# steps 15-19 side by side, ranked within each genotype and region.
#
# Usage: awk -v reference=WT -f prioritise.awk urbs_sites.tsv usd_sites.tsv access_sites.tsv \
#            start_access.tsv site_comparison.tsv conservation_motifs.tsv > candidates.tsv
#
# Inputs (seed 1 for steps 16-17):
#   1. urbs_sites.tsv (step 15, all genotypes): the candidates are the sites
#      with uRBS = yes (the 30S-seq rule), uRBS_fdr marks those that pass the FDR
#   2. usd_sites.tsv (step 16): site sequence, anti-SD duplex dG and dG_excess
#      (dG minus the median of its shuffled copies)
#   3. access_sites.tsv (step 17): acc, dG_open_gc, dG_total
#   4. start_access.tsv (step 17b): dG_open_start_gc of the gene's start region
#   5. site_comparison.tsv (step 15b; may be empty): the reference uRBS_fdr
#      sites in each other genotype
#   6. conservation_motifs.tsv (step 19; may be empty): conservation of the
#      uSD of each FarUTR uRBS in the gradient genomes, at the highest
#      threshold the motif passes (score >= 4: an ortholog motif of score >= 4)
#
# Evidence, each as a percentile among the uRBS of the same genotype and
# region (0: weakest, 1: strongest; ties share the mean percentile):
#   strength      mean of the percentiles of 30S/70S and of -q_position
#   usd           -dG_excess: pairing with the anti-SD beyond composition
#   access        -dG_total: anti-SD duplex plus the energy to open it
#   conservation  excess conservation of the uSD over the gradient genomes,
#                 (conserved - expected) / genomes with an ortholog; FarUTR
#                 only (in PreStart the SD-like motif is the canonical SD)
# score = mean of the evidence available. Rank, within genotype and region:
# uRBS_fdr first, then score. Equal weights: the columns are there to be
# re-weighted; the ranking only orders them.
#
# Best SD-like motif in the site, as in figure B7 and step 19: matches to
# AGGAGGU (3-7 nt), a G in place of an A counts as a mismatch; score =
# length, minus 1 with any mismatch; weak 3, mild 4, strong >= 5.

BEGIN {
    FS = OFS = "\t"
    if (reference == "") reference = "WT"
    consensus = "AGGAGGU"
    np = 0
    for (L = 3; L <= 7; L++)
        for (i = 1; i + L - 1 <= length(consensus); i++) {
            p = substr(consensus, i, L)
            if (p in seen_part) continue
            seen_part[p] = 1
            np++; part[np] = p; plen[np] = L
            rx = p; gsub(/A/, "[AG]", rx); prx[np] = "^" rx "$"
        }
}

{ sub(/\r$/, "") }

# 1. Sites of step 15: the uRBS are the candidates
FILENAME == ARGV[1] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) uc[$i] = i; next }
    if ($uc["uRBS"] != "yes") next
    g = $uc["genotype"]
    if (!(g in has_g)) { has_g[g] = 1; geno[++ngeno] = g }
    n++
    c_g[n] = g; c_l[n] = $uc["locus_tag"]; c_gene[n] = $uc["gene"]; c_r[n] = $uc["region"]
    c_s[n] = $uc["site_start"]; c_e[n] = $uc["site_end"]
    c_fdr[n] = $uc["uRBS_fdr"]; c_q[n] = $uc["q_position"]
    c_30[n] = $uc["reads_30S"]; c_ratio[n] = $uc["ratio_30S_70S"]; c_rs[n] = $uc["ratio_site_start"]
    id = g "_" c_l[n] "_" c_s[n]
    c_id[n] = id; idx[id] = n
    next
}

# 2. Step 16: sequence and pairing with the anti-SD
FILENAME == ARGV[2] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) sc[$i] = i; next }
    if (!($sc["id"] in idx)) next
    k = idx[$sc["id"]]
    c_seq[k] = $sc["sequence"]; c_dG[k] = $sc["dG"]; c_dGx[k] = $sc["dG_excess"]
    next
}

# 3. Step 17: accessibility
FILENAME == ARGV[3] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) ac[$i] = i; next }
    if (!($ac["id"] in idx)) next
    k = idx[$ac["id"]]
    c_acc[k] = $ac["acc"]; c_open[k] = $ac["dG_open_gc"]; c_tot[k] = $ac["dG_total"]
    next
}

# 4. Step 17b: start region of each gene
FILENAME == ARGV[4] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) st[$i] = i; next }
    start_gc[$st["genotype"], $st["locus_tag"]] = $st["dG_open_start_gc"]
    next
}

# 5. Step 15b: reference sites in the other genotypes
FILENAME == ARGV[5] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) cc[$i] = i; next }
    if ($cc["reference"] != reference) next
    o = $cc["genotype"]
    if (!(o in has_o)) { has_o[o] = 1; other[++nother] = o }
    key = $cc["reference"] SUBSEP $cc["locus_tag"] SUBSEP $cc["site_start"]
    cmp_l2[key, o] = $cc["log2_site_window"]; cmp_p[key, o] = $cc["p_site_window"]
    next
}

# 6. Step 19: the uSD of each FarUTR uRBS in the gradient genomes; the best
#    motif (highest score) whose 3' end lies in the site
FILENAME == ARGV[6] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) mc[$i] = i; next }
    if ($mc["group"] != "uSD" || $mc["role"] != "gradient" || $mc["ortholog"] != "yes") next
    # each motif appears once per threshold it passes: kept below, the highest
    # threshold (an ortholog motif at least as strong, up to the top threshold)
    key = $mc["genotype"] SUBSEP $mc["locus_tag"] SUBSEP $mc["end"]
    t = $mc["threshold"] + 0
    if (!(key in m_t) || t > m_t[key]) m_t[key] = t
    m_motif[key] = $mc["motif"]; m_score[key] = $mc["score"]
    m_n[key, t]++; m_c[key, t] += $mc["conserved"]; m_x[key, t] += $mc["expected"]
    next
}

# Best SD-like motif of s (RNA): sets best_seq, best_score; returns the score
function best_sd(s,    j, i, L, w, sc, x) {
    best_seq = "-"; best_score = 0; bx = 0
    for (j = 1; j <= np; j++) {
        L = plen[j]
        for (i = 1; i + L - 1 <= length(s); i++) {
            w = substr(s, i, L)
            if (w == part[j]) { sc = L; x = 1 }
            else if (w ~ prx[j]) { sc = L - 1; x = 0 }
            else continue
            if (sc > best_score || (sc == best_score && x > bx)) { best_score = sc; best_seq = w; bx = x }
        }
    }
    return best_score
}

function sd_class(s) { return (s >= 5) ? "strong" : (s == 4) ? "mild" : (s == 3) ? "weak" : "none" }

function num(x) { return (x != "" && x != "NA" && x != "-") }

# Percentile of value v[k] among the candidates of the same genotype and region
# with a value (0 lowest, 1 highest; ties share the mean); NA if none
function pct(v, k,    j, lo, eq, m) {
    if (!(k in v)) return "NA"
    lo = 0; eq = 0; m = 0
    for (j = 1; j <= n; j++) {
        if (c_g[j] != c_g[k] || c_r[j] != c_r[k] || !(j in v)) continue
        m++
        if (v[j] < v[k]) lo++
        else if (v[j] == v[k]) eq++
    }
    if (m == 1) return 0.5
    return (lo + (eq - 1) / 2) / (m - 1)
}

function f3(x) { return (x == "NA") ? "NA" : sprintf("%.3f", x) }

END {
    for (k = 1; k <= n; k++) {
        if (num(c_ratio[k])) v_ratio[k] = c_ratio[k]
        if (num(c_q[k]))     v_q[k] = -c_q[k]
        if (num(c_dGx[k]))   v_usd[k] = -c_dGx[k]
        if (num(c_tot[k]))   v_acc[k] = -c_tot[k]
        c_sd[k] = "-"; c_sds[k] = 0
        if (c_seq[k] != "") { best_sd(c_seq[k]); c_sd[k] = best_seq; c_sds[k] = best_score }
        # uSD of the site in step 19: best motif ending inside the site
        c_cm[k] = "NA"; c_cn[k] = "NA"; c_cc[k] = "NA"; c_cx[k] = "NA"; c_cex[k] = "NA"; bs = 0
        if (c_r[k] == "FarUTR")
            for (e = c_s[k]; e <= c_e[k]; e++) {
                key = c_g[k] SUBSEP c_l[k] SUBSEP e
                if (!(key in m_t) || m_score[key] <= bs) continue
                bs = m_score[key]; t = m_t[key]
                c_cm[k] = m_motif[key]; c_cn[k] = m_n[key, t]; c_cc[k] = m_c[key, t]; c_cx[k] = m_x[key, t]
                c_cex[k] = (m_c[key, t] - m_x[key, t]) / m_n[key, t]
                v_cons[k] = c_cex[k]
            }
    }
    for (k = 1; k <= n; k++) {
        a = pct(v_ratio, k); b = pct(v_q, k)
        p_str[k] = (a != "NA" && b != "NA") ? (a + b) / 2 : (a != "NA") ? a : b
        p_usd[k] = pct(v_usd, k); p_acc[k] = pct(v_acc, k); p_cons[k] = pct(v_cons, k)
        s = 0; m = 0
        if (p_str[k] != "NA")  { s += p_str[k];  m++ }
        if (p_usd[k] != "NA")  { s += p_usd[k];  m++ }
        if (p_acc[k] != "NA")  { s += p_acc[k];  m++ }
        if (p_cons[k] != "NA") { s += p_cons[k]; m++ }
        score[k] = (m > 0) ? s / m : -1; nev[k] = m
    }

    # order: genotype (as in urbs_sites), region (FarUTR first), uRBS_fdr, score
    for (k = 1; k <= n; k++) {
        for (gi = 1; gi <= ngeno; gi++) if (geno[gi] == c_g[k]) break
        ord[k] = k
        okey[k] = sprintf("%03d%d%d%012.6f", gi, (c_r[k] == "FarUTR") ? 0 : 1, (c_fdr[k] == "yes") ? 0 : 1, 2 - score[k])
    }
    for (i = 2; i <= n; i++) {
        t = ord[i]; j = i - 1
        while (j >= 1 && okey[ord[j]] > okey[t]) { ord[j + 1] = ord[j]; j-- }
        ord[j + 1] = t
    }

    printf "genotype\tregion\trank\tlocus_tag\tgene\tsite_start\tsite_end\tuRBS_fdr\tq_position\treads_30S\tratio_30S_70S\tratio_site_start"
    printf "\tsd_motif\tsd_score\tsd_class\tdG\tdG_excess\tacc\tdG_open_gc\tdG_total\tstart_dG_open_gc"
    printf "\tusd_motif\tusd_genomes\tusd_conserved\tusd_expected\tusd_excess"
    for (oi = 1; oi <= nother; oi++) printf "\t%s_log2_site_window\t%s_p_site_window", other[oi], other[oi]
    printf "\tpct_strength\tpct_usd\tpct_access\tpct_conservation\tevidence\tscore\n"
    prev = ""
    for (i = 1; i <= n; i++) {
        k = ord[i]
        grp = c_g[k] SUBSEP c_r[k]
        rank = (grp == prev) ? rank + 1 : 1; prev = grp
        sg = ((c_g[k], c_l[k]) in start_gc) ? start_gc[c_g[k], c_l[k]] : "NA"
        printf "%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s", c_g[k], c_r[k], rank, c_l[k], c_gene[k], c_s[k], c_e[k],
               c_fdr[k], c_q[k], c_30[k], c_ratio[k], c_rs[k]
        printf "\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s", c_sd[k], c_sds[k], sd_class(c_sds[k]),
               num(c_dG[k]) ? c_dG[k] : "NA", num(c_dGx[k]) ? c_dGx[k] : "NA", num(c_acc[k]) ? c_acc[k] : "NA",
               num(c_open[k]) ? c_open[k] : "NA", num(c_tot[k]) ? c_tot[k] : "NA", sg
        printf "\t%s\t%s\t%s\t%s\t%s", c_cm[k], c_cn[k], c_cc[k], (c_cx[k] == "NA") ? "NA" : sprintf("%.2f", c_cx[k]),
               f3(c_cex[k])
        key = c_g[k] SUBSEP c_l[k] SUBSEP c_s[k]
        for (oi = 1; oi <= nother; oi++)
            printf "\t%s\t%s", ((key, other[oi]) in cmp_l2) ? cmp_l2[key, other[oi]] : "NA",
                   ((key, other[oi]) in cmp_p) ? cmp_p[key, other[oi]] : "NA"
        printf "\t%s\t%s\t%s\t%s\t%d\t%s\n", f3(p_str[k]), f3(p_usd[k]), f3(p_acc[k]), f3(p_cons[k]), nev[k],
               (score[k] < 0) ? "NA" : sprintf("%.3f", score[k])
    }
}
