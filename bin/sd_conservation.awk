# Conservation of the position of SD-like motifs in orthologous 5' regions
# (step 19): is the SD-like motif of a uRBS (uSD) kept at a similar distance
# from the start codon in related bacteria, more than the other SD-like motifs
# of the same 5'UTRs?
#
# Usage: awk -v tol=10 -v thresholds=4,3 -v upstream=420 -v motifs_out=conservation_motifs.tsv \
#            -f sd_conservation.awk genome.fa gene_tss.tsv tested_genes.tsv urbs_sites.tsv \
#            panel.tsv orthologs.tsv > conservation_summary.tsv
#
# Inputs:
#   1. The genome of the query (FASTA), 2. gene_tss.tsv (assign_tss.awk),
#   3. tested_genes.tsv and 4. urbs_sites.tsv (call_urbs.awk, all genotypes),
#   5. the panel (assets/conservation_panel.tsv: accession species short role
#      rank clade; role query, gradient or distant),
#   6. orthologs.tsv (ortholog_upstream.awk, every genome of the panel).
#
# SD-like motifs, as in figure B7 (classes of 30S-seq, Fig. 4i): matches to
# the SD consensus AGGAGGU, where a G in place of a consensus A counts as a
# match with a mismatch. Score = matching nucleotides, minus 1 when there is
# any A-to-G mismatch: weak 3, mild 4, strong >= 5. Position of a motif: the
# offset of its 3' end from the first base of the start codon.
#
# Motifs of the query, per genotype (each threshold T of `thresholds`: motifs
# with score >= T):
#   uSD          best motif of each FarUTR uRBS (uRBS or uRBS_fdr)
#   uSD_fdr      the same, uRBS_fdr only
#   site_SD      best motif of each FarUTR site that is not a uRBS
#   other_same   every other motif in the FarUTR part (3' end at -20 or
#                upstream) of the 5'UTRs that hold a FarUTR uRBS, not
#                overlapping any site of the gene (non-overlapping motifs, best
#                first)
#   other_all    the same in the 5'UTRs of every gene tested
#   canonical    best motif with its 3' end from -19 to -3 of every gene
#                tested (the Shine-Dalgarno; positive control)
#
# A motif at position d is conserved in a genome when the ortholog has an
# SD-like motif of score >= T with its 3' end within d +- tol, and in the same
# region: at -20 or upstream for the FarUTR groups (so that the canonical SD of
# the ortholog does not count as a conserved uSD), at -3 or upstream for the
# canonical SD. Expected by chance (p0): the share of positions x of the
# ortholog for which x +- tol (with the same limit) holds such a motif; x from
# -U to -20 for the FarUTR groups (U: length of the query 5'UTR) and from
# -max(U, 40) to -3 for the canonical SD (chance of an SD anywhere in the
# 5'UTR).
#
# Output (stdout): genotype threshold group species metric value
#   per genome and pooled over the gradient genomes (species = gradient):
#   motifs, with_ortholog, conserved, expected, obs_exp, z;
#   uSD against the other motifs (group uSD|other_same, ...; species gradient):
#   Mann-Whitney of the excess per motif, (conserved - expected) / genomes with
#   an ortholog, over the gradient genomes.
#   Genes with an ortholog in each genome: group genes, metric tested_genes,
#   with_ortholog.
# motifs_out: one row per motif and genome.

BEGIN {
    FS = OFS = "\t"
    if (tol == "") tol = 10
    if (thresholds == "") thresholds = "4,3"
    if (upstream == "") upstream = 420
    nt = split(thresholds, T, ",")
    tmin = T[1]; for (i = 2; i <= nt; i++) if (T[i] < tmin) tmin = T[i]
    comp["A"] = "U"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N"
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
    ngroups = split("uSD uSD_fdr site_SD other_same other_all canonical", group_list, " ")
}

{ sub(/\r$/, "") }

# 1. Genome of the query, line by line
FILENAME == ARGV[1] {
    if (/^>/) { chrom = substr($1, 2); sub(/ .*/, "", chrom); nl[chrom] = 0; next }
    k = ++nl[chrom]
    gline[chrom, k] = toupper($0)
    if (k == 1) llen[chrom] = length($0)
    next
}

# 2. Genes with a TSS
FILENAME == ARGV[2] {
    if (FNR == 1) next
    gchrom[$1] = $3; gstrand[$1] = $4; p0[$1] = $5; utr[$1] = $8
    next
}

# 3. Genes tested per genotype
FILENAME == ARGV[3] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) tcol[$i] = i; next }
    g = $tcol["genotype"]; l = $tcol["locus_tag"]
    if (!(l in gchrom)) next
    if (!(g in has_genotype)) { has_genotype[g] = 1; geno[++ngeno] = g }
    ntg[g]++; tgene[g, ntg[g]] = l; gname[l] = $tcol["gene"]
    next
}

# 4. Sites of step 15
FILENAME == ARGV[4] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
    g = $col["genotype"]; l = $col["locus_tag"]
    if (!(l in gchrom)) next
    k = ++ns[g, l]
    s_s[g, l, k] = $col["site_start"]; s_e[g, l, k] = $col["site_end"]; s_r[g, l, k] = $col["region"]
    s_c[g, l, k] = ($col["uRBS_fdr"] == "yes") ? "uRBS_fdr" : ($col["uRBS"] == "yes") ? "uRBS" : "site"
    if (s_r[g, l, k] == "FarUTR" && s_c[g, l, k] != "site") far_urbs[g, l] = 1
    next
}

# 5. Panel
FILENAME == ARGV[5] {
    if (FNR == 1) next
    if ($4 == "query") next
    nacc++; acc[nacc] = $1; short[$1] = $3; role[$1] = $4
    next
}

# 6. Orthologs
{
    oseq[$1, $2] = $8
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

# RNA sequence of offsets a..b of a query gene, on its strand
function region_seq(l, a, b,    s, i, out, c) {
    if (gstrand[l] == "+") { s = genome(gchrom[l], p0[l] + 1 + a, b - a + 1); gsub(/T/, "U", s); return s }
    s = genome(gchrom[l], p0[l] + 1 - b, b - a + 1)
    out = ""
    for (i = length(s); i >= 1; i--) { c = substr(s, i, 1); out = out ((c in comp) ? comp[c] : "N") }
    return out
}

# Every match of a part of the consensus in s: cand_* arrays (1-based start,
# length, score, exact). Returns their number.
function scan(s,    n, j, i, L, w) {
    n = 0
    for (j = 1; j <= np; j++) {
        L = plen[j]
        for (i = 1; i + L - 1 <= length(s); i++) {
            w = substr(s, i, L)
            if (w == part[j])        { n++; cand_i[n] = i; cand_l[n] = L; cand_s[n] = L;     cand_x[n] = 1 }
            else if (w ~ prx[j])     { n++; cand_i[n] = i; cand_l[n] = L; cand_s[n] = L - 1; cand_x[n] = 0 }
        }
    }
    return n
}

# Non-overlapping motifs of s, best first (score, then exact, then longer,
# then 5'-most): sel_i, sel_l, sel_s. Returns their number.
function motifs(s,    n, m, used, k, b, j, ok, a) {
    n = scan(s); m = 0
    split("", used)
    while (1) {
        b = 0
        for (k = 1; k <= n; k++) {
            if (k in used) continue
            if (!b || cand_s[k] > cand_s[b] || (cand_s[k] == cand_s[b] && (cand_x[k] > cand_x[b] ||
                (cand_x[k] == cand_x[b] && (cand_l[k] > cand_l[b] || (cand_l[k] == cand_l[b] && cand_i[k] < cand_i[b]))))))
                b = k
        }
        if (!b) break
        used[b] = 1
        ok = 1
        for (a = 1; a <= m; a++)
            if (cand_i[b] <= sel_i[a] + sel_l[a] - 1 && cand_i[b] + cand_l[b] - 1 >= sel_i[a]) { ok = 0; break }
        if (ok) { m++; sel_i[m] = cand_i[b]; sel_l[m] = cand_l[b]; sel_s[m] = cand_s[b] }
    }
    return m
}

# Best score of a motif ending at each offset of an ortholog (cached):
# oend[a, l, offset]
function ortholog_ends(a, l,    s, n, k, e) {
    if ((a, l) in oscanned) return
    oscanned[a, l] = 1
    s = oseq[a, l]
    n = scan(s)
    for (k = 1; k <= n; k++) {
        e = cand_i[k] + cand_l[k] - 2 - upstream      # offset of the 3' end
        if (!((a, l, e) in oend) || cand_s[k] > oend[a, l, e]) oend[a, l, e] = cand_s[k]
    }
}

# A motif of score >= t ending within d +- tol, and at `cap` or upstream
function has_motif(a, l, d, t, cap,    e, last) {
    last = (d + tol < cap) ? d + tol : cap
    for (e = d - tol; e <= last; e++) if (((a, l, e) in oend) && oend[a, l, e] >= t) return 1
    return 0
}

# Expected by chance: share of positions x in lo..hi of the ortholog for which
# x +- tol holds a motif of score >= t.
# It depends on the genome, gene, t and region, not on the motif, so it is
# computed once per combination and cached; and each window x +- tol is read
# from a running count of motif 3' ends (one subtraction) instead of looking at
# its 2 tol + 1 positions. Recomputing it for every motif and position was
# ~4e8 lookups (2000 motifs x 12 genomes x 2 thresholds x 400 positions x 21);
# this way it is a few million, with the same result.
function chance(a, l, t, lo, hi,    key, e, c, pc, x, hits, npos) {
    key = a SUBSEP l SUBSEP t SUBSEP lo SUBSEP hi
    if (key in p_chance) return p_chance[key]
    # running count of 3' ends with a motif of score >= t, at hi or upstream
    c = 0
    for (e = lo - tol - 1; e <= hi + tol; e++) {
        if (e <= hi && ((a, l, e) in oend) && oend[a, l, e] >= t) c++
        pc[e] = c
    }
    hits = 0; npos = 0
    for (x = lo; x <= hi; x++) { npos++; if (pc[x + tol] - pc[x - tol - 1] > 0) hits++ }
    p_chance[key] = npos ? hits / npos : 0
    return p_chance[key]
}

function overlaps_site(g, l, a, b,    k) {
    for (k = 1; k <= ns[g, l]; k++) if (a <= s_e[g, l, k] && b >= s_s[g, l, k]) return 1
    return 0
}

function add_motif(g, grp, l, end, seq, score, lo, hi) {
    nm++
    m_g[nm] = g; m_grp[nm] = grp; m_l[nm] = l; m_end[nm] = end; m_seq[nm] = seq; m_sc[nm] = score
    m_lo[nm] = lo; m_hi[nm] = hi
}

# Best motif of the window a..b of a gene (offsets), into group grp
function best_in(g, grp, l, a, b, lo, hi,    s, m) {
    s = region_seq(l, a, b)
    m = motifs(s)
    if (m && sel_s[1] >= tmin)
        add_motif(g, grp, l, a + sel_i[1] + sel_l[1] - 2, substr(s, sel_i[1], sel_l[1]), sel_s[1], lo, hi)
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

function fmt(v) { return (v == "NA") ? "NA" : sprintf("%.4g", v) }

# Mann-Whitney: x (n1) against y (n2), two-sided; P_higher = P(x > y)
function mw(g, t, grp, name, x, n1, y, n2,    a, b, u, z, pv) {
    u = 0
    for (a = 1; a <= n1; a++)
        for (b = 1; b <= n2; b++) u += (x[a] > y[b]) ? 1 : (x[a] == y[b]) ? 0.5 : 0
    pv = "NA"
    if (n1 > 0 && n2 > 0) {
        z = (u - n1 * n2 / 2) / sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
        pv = sprintf("%.3g", erfc(((z < 0) ? -z : z) / sqrt(2)))
    }
    print g, t, grp, "gradient", "n_" name, n1
    print g, t, grp, "gradient", "n_" name "_reference", n2
    print g, t, grp, "gradient", "median_" name, fmt(median(x, n1))
    print g, t, grp, "gradient", "median_" name "_reference", fmt(median(y, n2))
    print g, t, grp, "gradient", "P_higher_" name, (n1 * n2 > 0) ? sprintf("%.3f", u / (n1 * n2)) : "NA"
    print g, t, grp, "gradient", "mann_whitney_p_" name, pv
}

END {
    # ---- motifs of the query ----
    for (gi = 1; gi <= ngeno; gi++) {
        g = geno[gi]
        for (ti = 1; ti <= ntg[g]; ti++) {
            l = tgene[g, ti]; U = utr[l]
            # FarUTR part of the 5'UTR: every motif not in a site
            if (U >= 20) {
                s = region_seq(l, -U, -20)
                m = motifs(s)
                for (k = 1; k <= m; k++) {
                    if (sel_s[k] < tmin) continue
                    a = -U + sel_i[k] - 1; b = a + sel_l[k] - 1
                    if (overlaps_site(g, l, a, b)) continue
                    add_motif(g, "other_all", l, b, substr(s, sel_i[k], sel_l[k]), sel_s[k], -U, -20)
                    if ((g, l) in far_urbs)
                        add_motif(g, "other_same", l, b, substr(s, sel_i[k], sel_l[k]), sel_s[k], -U, -20)
                }
            }
            # canonical SD: best motif ending at -19..-3
            a = (U < 25) ? -U : -25
            s = region_seq(l, a, -3)
            n = scan(s); bk = 0
            for (k = 1; k <= n; k++) {
                e = a + cand_i[k] + cand_l[k] - 2
                if (e < -19 || e > -3) continue
                if (!bk || cand_s[k] > cand_s[bk] || (cand_s[k] == cand_s[bk] && cand_x[k] > cand_x[bk])) bk = k
            }
            if (bk && cand_s[bk] >= tmin)
                add_motif(g, "canonical", l, a + cand_i[bk] + cand_l[bk] - 2, substr(s, cand_i[bk], cand_l[bk]),
                          cand_s[bk], (U > 40) ? -U : -40, -3)
            # FarUTR sites
            for (k = 1; k <= ns[g, l]; k++) {
                if (s_r[g, l, k] != "FarUTR") continue
                if (s_c[g, l, k] == "site") { best_in(g, "site_SD", l, s_s[g, l, k], s_e[g, l, k], -U, -20); continue }
                best_in(g, "uSD", l, s_s[g, l, k], s_e[g, l, k], -U, -20)
                if (s_c[g, l, k] == "uRBS_fdr") best_in(g, "uSD_fdr", l, s_s[g, l, k], s_e[g, l, k], -U, -20)
            }
        }
    }

    # the same motif found twice (overlapping sites of one gene) counts once
    for (i = 1; i <= nm; i++) {
        key = m_g[i] SUBSEP m_grp[i] SUBSEP m_l[i] SUBSEP m_end[i] SUBSEP m_seq[i]
        if (key in dup) { drop[i] = 1; continue }
        dup[key] = 1
    }

    # ---- genes with an ortholog ----
    print "genotype", "threshold", "group", "species", "metric", "value"
    for (gi = 1; gi <= ngeno; gi++) {
        g = geno[gi]
        for (ai = 1; ai <= nacc; ai++) {
            a = acc[ai]; c = 0
            for (ti = 1; ti <= ntg[g]; ti++) if ((a, tgene[g, ti]) in oseq) c++
            print g, "NA", "genes", a, "tested_genes", ntg[g]
            print g, "NA", "genes", a, "with_ortholog", c
        }
    }

    # ---- conservation of each motif in each genome ----
    if (motifs_out != "")
        print "genotype", "threshold", "group", "locus_tag", "gene", "motif", "score", "end", "species", "role",
              "ortholog", "conserved", "expected" > motifs_out
    for (i = 1; i <= nm; i++) {
        if (i in drop) continue
        for (ai = 1; ai <= nacc; ai++) {
            a = acc[ai]; l = m_l[i]
            if (!((a, l) in oseq)) {
                for (tt = 1; tt <= nt; tt++) if (m_sc[i] >= T[tt] && motifs_out != "")
                    print m_g[i], T[tt], m_grp[i], l, gname[l], m_seq[i], m_sc[i], m_end[i], a, role[a],
                          "no", "NA", "NA" > motifs_out
                continue
            }
            ortholog_ends(a, l)
            for (tt = 1; tt <= nt; tt++) {
                t = T[tt]
                if (m_sc[i] < t) continue
                cons = has_motif(a, l, m_end[i], t, m_hi[i])
                pe = chance(a, l, t, m_lo[i], m_hi[i])
                kk = m_g[i] SUBSEP t SUBSEP m_grp[i]
                if (!(kk in known)) { known[kk] = 1; nk++; klist[nk] = kk }
                n_or[kk, a]++; n_cons[kk, a] += cons; n_exp[kk, a] += pe; n_var[kk, a] += pe * (1 - pe)
                if (role[a] == "gradient") {
                    mo_n[i, t]++; mo_c[i, t] += cons; mo_e[i, t] += pe
                    n_or[kk, "gradient"]++; n_cons[kk, "gradient"] += cons
                    n_exp[kk, "gradient"] += pe; n_var[kk, "gradient"] += pe * (1 - pe)
                }
                if (motifs_out != "")
                    print m_g[i], t, m_grp[i], l, gname[l], m_seq[i], m_sc[i], m_end[i], a, role[a],
                          "yes", cons, sprintf("%.3f", pe) > motifs_out
            }
        }
        for (tt = 1; tt <= nt; tt++) if (m_sc[i] >= T[tt]) n_mot[m_g[i] SUBSEP T[tt] SUBSEP m_grp[i]]++
    }

    # ---- per genome and pooled ----
    for (ki = 1; ki <= nk; ki++) {
        kk = klist[ki]; split(kk, kp, SUBSEP)
        for (ai = 0; ai <= nacc; ai++) {
            a = (ai == 0) ? "gradient" : acc[ai]
            if (!((kk, a) in n_or)) continue
            o = n_cons[kk, a]; e = n_exp[kk, a]; v = n_var[kk, a]
            print kp[1], kp[2], kp[3], a, "motifs", n_mot[kk]
            print kp[1], kp[2], kp[3], a, "with_ortholog", n_or[kk, a]
            print kp[1], kp[2], kp[3], a, "conserved", o
            print kp[1], kp[2], kp[3], a, "expected", sprintf("%.2f", e)
            print kp[1], kp[2], kp[3], a, "obs_exp", (e > 0) ? sprintf("%.3f", o / e) : "NA"
            print kp[1], kp[2], kp[3], a, "z", (v > 0) ? sprintf("%.3f", (o - e) / sqrt(v)) : "NA"
        }
    }

    # ---- uSD against the other motifs: excess per motif over the gradient ----
    split("uSD:other_same uSD:other_all uSD_fdr:other_all site_SD:other_all canonical:other_all", pairs, " ")
    for (gi = 1; gi <= ngeno; gi++) {
        g = geno[gi]
        for (tt = 1; tt <= nt; tt++) {
            t = T[tt]
            for (pi = 1; pi in pairs; pi++) {
                split(pairs[pi], pp, ":")
                n1 = 0; n2 = 0; split("", xa); split("", ya)
                for (i = 1; i <= nm; i++) {
                    if (i in drop || m_g[i] != g || !((i, t) in mo_n)) continue
                    v = (mo_c[i, t] - mo_e[i, t]) / mo_n[i, t]
                    if (m_grp[i] == pp[1]) xa[++n1] = v
                    else if (m_grp[i] == pp[2]) ya[++n2] = v
                }
                mw(g, t, pp[1] "|" pp[2], "excess", xa, n1, ya, n2)
            }
        }
    }
}
