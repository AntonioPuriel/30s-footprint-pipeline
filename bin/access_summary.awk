# Accessibility of the step 16 windows from RNAplfold opening energies (step 17).
#
# Usage: awk -v temperature=37 -f access_summary.awk contexts.tsv usd_sites.tsv *_openen \
#            > access_sites.tsv 2> access_summary.tsv
#
# Inputs:
#   1. contexts.tsv (access_context.awk): locus tag, offset of the first base
#      of the folded sequence, length.
#   2. usd_sites.tsv (step 16): every site and background window, with its
#      anti-SD duplex (dG, pair_start, pair_end; offsets from the start codon).
#   3. The RNAplfold -O files, <locus_tag>_openen: per position i, the energy
#      needed to open (leave unpaired) the stretch of u bases that ends at i,
#      for u = 1 .. -u.
#
# Per window:
#   gc            G+C fraction of the window
#   acc           mean probability that each base of the window is unpaired
#                 (exp(-E/kT) of the u = 1 opening energies)
#   dG_open       energy to open the whole window (kcal/mol; lower: more accessible)
#   dG_open_gc    dG_open minus its value expected from G+C and length, fitted
#                 by least squares on the background windows of the same
#                 genotype and region. The composition control: negative when
#                 the window is more open than its composition predicts.
#   dG_open_pair  energy to open the bases paired with the anti-SD in step 16
#   dG_total      dG (anti-SD duplex) + dG_open_pair: the duplex once the 30S
#                 has to open the local structure (as in IntaRNA). NA when no
#                 base pairs with the anti-SD.
#
# Summary, per genotype, region and class (uRBS_fdr, uRBS, site), each against
# the background windows of the same genotype and region, for acc, dG_open,
# dG_open_gc and dG_total: n, medians, and P(class value < background value)
# with a two-sided Mann-Whitney test (normal approximation, no tie correction).
# For the energies P > 0.5 means the class is more accessible than the
# background; for acc, P < 0.5.
#
# Output (stdout): one line per window.
# Summary (stderr): genotype region class metric value.

BEGIN {
    FS = OFS = "\t"
    if (temperature == "") temperature = 37
    kT = 0.0019872 * (temperature + 273.15)
}

{ sub(/\r$/, "") }

# First file: contexts
FILENAME == ARGV[1] { from[$1] = $2; next }

# Second file: windows of step 16
FILENAME == ARGV[2] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
    l = $col["locus_tag"]
    if (!(l in from)) { nocontext++; next }
    n++
    id[n] = $col["id"]; geno[n] = $col["genotype"]; cls[n] = $col["class"]; loc[n] = l
    gname[n] = $col["gene"]; reg[n] = $col["region"]
    ws[n] = $col["start"] + 0; we[n] = $col["end"] + 0
    dg[n] = $col["dG"]; pa[n] = $col["pair_start"]; pb[n] = $col["pair_end"]
    s = $col["sequence"]; len = length(s); g = gsub(/[GC]/, "", s)
    gc[n] = (len > 0) ? g / len : 0
    # opening energies to read: each base (u = 1), the whole window, the paired stretch
    for (p = ws[n]; p <= we[n]; p++) want[l, p, 1] = 1
    want[l, we[n], we[n] - ws[n] + 1] = 1
    if (pa[n] != "NA" && pb[n] != "NA") want[l, pb[n] + 0, pb[n] - pa[n] + 1] = 1
    next
}

# RNAplfold files: <locus_tag>_openen
FNR == 1 {
    l = FILENAME; sub(/.*\//, "", l); sub(/_openen$/, "", l)
    if (!(l in from)) { l = ""; nextfile }
    nfiles++
}

/^ *#/ { next }

{
    off = from[l] + $1 - 1
    for (u = 1; u < NF; u++)
        if ((l, off, u) in want) { E[l, off, u] = $(u + 1); got[l] = 1 }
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

# One class against its background, for one measure
function compare(g, r, c, x, n1, y, n2, name,    a, b, u, z, pv) {
    u = 0
    for (a = 1; a <= n1; a++)
        for (b = 1; b <= n2; b++) u += (x[a] < y[b]) ? 1 : (x[a] == y[b]) ? 0.5 : 0
    pv = 1
    if (n1 > 0 && n2 > 0) {
        z = (u - n1 * n2 / 2) / sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
        pv = erfc(((z < 0) ? -z : z) / sqrt(2))
    }
    printf "%s\t%s\t%s\tn_%s\t%d\n", g, r, c, name, n1 > "/dev/stderr"
    printf "%s\t%s\t%s\tn_%s_background\t%d\n", g, r, c, name, n2 > "/dev/stderr"
    printf "%s\t%s\t%s\tmedian_%s\t%s\n", g, r, c, name, median(x, n1) > "/dev/stderr"
    printf "%s\t%s\t%s\tmedian_%s_background\t%s\n", g, r, c, name, median(y, n2) > "/dev/stderr"
    printf "%s\t%s\t%s\tP_lower_%s\t%.3f\n", g, r, c, name, ((n1 * n2 > 0) ? u / (n1 * n2) : 0.5) > "/dev/stderr"
    printf "%s\t%s\t%s\tmann_whitney_p_%s\t%.3g\n", g, r, c, name, pv > "/dev/stderr"
}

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

END {
    if (nfiles == 0) { print "no RNAplfold files read" > "/dev/stderr"; exit 1 }
    print "genotype", "region", "class", "metric", "value" > "/dev/stderr"
    for (i = 1; i <= n; i++) {
        l = loc[i]
        if (!(l in got)) { missing++; ok[i] = 0; continue }
        s = 0; m = 0
        for (p = ws[i]; p <= we[i]; p++) if ((l, p, 1) in E && E[l, p, 1] != "NA") { s += exp(-E[l, p, 1] / kT); m++ }
        acc[i] = (m > 0) ? s / m : "NA"
        k = we[i] - ws[i] + 1
        dop[i] = ((l, we[i], k) in E && E[l, we[i], k] != "NA") ? E[l, we[i], k] + 0 : "NA"
        dpp[i] = "NA"; dtot[i] = "NA"
        if (pa[i] != "NA" && pb[i] != "NA") {
            k = pb[i] - pa[i] + 1
            if ((l, pb[i] + 0, k) in E && E[l, pb[i] + 0, k] != "NA") {
                dpp[i] = E[l, pb[i] + 0, k] + 0
                dtot[i] = dg[i] + dpp[i]
            }
        }
        ok[i] = (acc[i] != "NA" && dop[i] != "NA")
        if (!ok[i]) skipped++
        # background fit of dG_open on G+C and length, per genotype and region
        if (ok[i] && cls[i] == "background") {
            key = geno[i] SUBSEP reg[i]
            x1 = gc[i]; x2 = we[i] - ws[i] + 1; yv = dop[i]
            S[key, 1, 1]++; S[key, 1, 2] += x1; S[key, 1, 3] += x2
            S[key, 2, 2] += x1 * x1; S[key, 2, 3] += x1 * x2; S[key, 3, 3] += x2 * x2
            V[key, 1] += yv; V[key, 2] += x1 * yv; V[key, 3] += x2 * yv
            fits[key] = 1
        }
    }
    for (key in fits) {
        delete mm; delete vv; delete bb
        for (a = 1; a <= 3; a++) { vv[a] = V[key, a]; for (b = a; b <= 3; b++) mm[a, b] = mm[b, a] = S[key, a, b] }
        if (solve3(mm, vv, bb)) { b0[key] = bb[1]; b1[key] = bb[2]; b2[key] = bb[3]; fitted[key] = 1 }
        split(key, q, SUBSEP)
        printf "%s\t%s\tbackground\tfit_dG_open\t%.3f + %.3f*gc + %.4f*length\n", q[1], q[2], bb[1], bb[2], bb[3] > "/dev/stderr"
    }

    print "id", "genotype", "class", "locus_tag", "gene", "region", "start", "end", "gc",
          "dG", "pair_start", "pair_end", "acc", "dG_open", "dG_open_gc", "dG_open_pair", "dG_total"
    for (i = 1; i <= n; i++) {
        if (!ok[i]) continue
        key = geno[i] SUBSEP reg[i]
        res = (key in fitted) ? dop[i] - (b0[key] + b1[key] * gc[i] + b2[key] * (we[i] - ws[i] + 1)) : "NA"
        print id[i], geno[i], cls[i], loc[i], gname[i], reg[i], ws[i], we[i], sprintf("%.3f", gc[i]),
              dg[i], pa[i], pb[i], sprintf("%.4f", acc[i]), sprintf("%.2f", dop[i]),
              (res == "NA") ? "NA" : sprintf("%.2f", res),
              (dpp[i] == "NA") ? "NA" : sprintf("%.2f", dpp[i]),
              (dtot[i] == "NA") ? "NA" : sprintf("%.2f", dtot[i])
        k = geno[i] SUBSEP reg[i] SUBSEP cls[i]
        c = ++cnt[k]; vA[k, c] = acc[i]; vO[k, c] = dop[i]; vG[k, c] = res
        if (dtot[i] != "NA") { c2 = ++cntT[k]; vT[k, c2] = dtot[i] }
        groups[k] = 1
    }
    # windows lost on the way: no folded context, no RNAplfold output, no opening energy
    printf "all\tall\tall\twindows_without_context\t%d\n", nocontext > "/dev/stderr"
    printf "all\tall\tall\twindows_without_plfold\t%d\n", missing > "/dev/stderr"
    printf "all\tall\tall\twindows_without_energy\t%d\n", skipped > "/dev/stderr"
    for (k in groups) {
        split(k, q, SUBSEP)
        if (q[3] == "background") continue
        bk = q[1] SUBSEP q[2] SUBSEP "background"
        n1 = cnt[k] + 0; n2 = cnt[bk] + 0
        delete x; delete y
        for (a = 1; a <= n1; a++) x[a] = vA[k, a]
        for (b = 1; b <= n2; b++) y[b] = vA[bk, b]
        compare(q[1], q[2], q[3], x, n1, y, n2, "acc")
        delete x; delete y
        for (a = 1; a <= n1; a++) x[a] = vO[k, a]
        for (b = 1; b <= n2; b++) y[b] = vO[bk, b]
        compare(q[1], q[2], q[3], x, n1, y, n2, "dG_open")
        delete x; delete y; m1 = 0; m2 = 0
        for (a = 1; a <= n1; a++) if (vG[k, a] != "NA") x[++m1] = vG[k, a]
        for (b = 1; b <= n2; b++) if (vG[bk, b] != "NA") y[++m2] = vG[bk, b]
        compare(q[1], q[2], q[3], x, m1, y, m2, "dG_open_gc")
        delete x; delete y
        m1 = cntT[k] + 0; m2 = cntT[bk] + 0
        for (a = 1; a <= m1; a++) x[a] = vT[k, a]
        for (b = 1; b <= m2; b++) y[b] = vT[bk, b]
        compare(q[1], q[2], q[3], x, m1, y, m2, "dG_total")
    }
}
