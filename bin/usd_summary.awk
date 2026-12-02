# Pairing of the step 15 sites with the anti-Shine-Dalgarno (step 16).
#
# Usage:
#   awk -v probe=GAUCACCUCCUUA '{ print ">" $1; print $9; print probe }' windows.tsv | RNAduplex > duplex.txt
#   awk -v shuffles=20 -v probe=GAUCACCUCCUUA -f usd_shuffle.awk windows.tsv | RNAduplex > shuffled.txt
#   awk -v strong=-4.5 -f usd_summary.awk windows.tsv duplex.txt shuffled.txt \
#       > usd_sites.tsv 2> usd_summary.tsv
#
# Inputs: the windows of usd_windows.awk, the RNAduplex output of each window
# with the anti-SD (3' end of the 16S rRNA), and of its shuffled copies
# (usd_shuffle.awk, ids id#k). Per pair RNAduplex writes >id, then
# "structure  i,j : k,l  (dG)".
#
# Per window:
#   dG           best duplex with the anti-SD (kcal/mol; RNAduplex can give a
#                positive value when nothing pairs)
#   pair_start, pair_end   offsets of the paired bases of the window
#   dG_shuffled  median dG of the shuffled copies (same bases, no motif)
#   dG_excess    dG - dG_shuffled: negative when the order of the bases, not
#                only their G+C, makes the duplex. The composition control.
#
# Summary, per genotype, region (FarUTR, PreStart) and class (uRBS_fdr, uRBS,
# site), each against the background windows of the same genotype and region,
# for dG and for dG_excess: n, medians, fraction with dG <= strong (an SD-like
# duplex), and P(class value < background value) with a two-sided
# Mann-Whitney test (normal approximation, no tie correction). P > 0.5: the
# class pairs better than the background.
#
# Output (stdout): one line per window.
# Summary (stderr): genotype region class metric value.

BEGIN {
    FS = OFS = "\t"
    if (strong == "") strong = -4.5
}

# First file: the windows
FILENAME == ARGV[1] {
    n++
    id[n] = $1; geno[n] = $2; cls[n] = $3; loc[n] = $4; gname[n] = $5
    reg[n] = $6; ws[n] = $7; we[n] = $8; wseq[n] = $9
    row[$1] = n
    next
}

/^>/ { cur = substr($1, 2); next }

{
    dg = $0; sub(/.*\(/, "", dg); sub(/\).*/, "", dg); gsub(/ /, "", dg)
    if (FILENAME == ARGV[2]) {
        if (!(cur in row)) next
        i = row[cur]
        dgv[i] = dg + 0; done[i] = 1
        split($0, f, / +/)
        split(f[2], r, ",")
        pa[i] = (r[1] != "") ? ws[i] + r[1] - 1 : "NA"
        pb[i] = (r[2] != "") ? ws[i] + r[2] - 1 : "NA"
    }
    else {
        base = cur; sub(/#[0-9]+$/, "", base)
        if (!(base in row)) next
        i = row[base]
        k = ++nsh[i]; sh[i, k] = dg + 0
    }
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
    return y * exp(-x * x)
}

# One class against its background, for one measure
function compare(g, r, c, x, n1, y, n2, name, with_strong,    a, b, u, z, pv, s1, s2) {
    u = 0; s1 = 0; s2 = 0
    for (a = 1; a <= n1; a++) {
        if (x[a] <= strong) s1++
        for (b = 1; b <= n2; b++) u += (x[a] < y[b]) ? 1 : (x[a] == y[b]) ? 0.5 : 0
    }
    for (b = 1; b <= n2; b++) if (y[b] <= strong) s2++
    pv = 1
    if (n1 > 0 && n2 > 0) {
        z = (u - n1 * n2 / 2) / sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
        pv = erfc(((z < 0) ? -z : z) / sqrt(2))
    }
    printf "%s\t%s\t%s\tmedian_%s\t%s\n", g, r, c, name, median(x, n1) > "/dev/stderr"
    printf "%s\t%s\t%s\tmedian_%s_background\t%s\n", g, r, c, name, median(y, n2) > "/dev/stderr"
    if (with_strong) {
        printf "%s\t%s\t%s\tfraction_strong\t%.3f\n", g, r, c, ((n1 > 0) ? s1 / n1 : 0) > "/dev/stderr"
        printf "%s\t%s\t%s\tfraction_strong_background\t%.3f\n", g, r, c, ((n2 > 0) ? s2 / n2 : 0) > "/dev/stderr"
    }
    printf "%s\t%s\t%s\tP_lower_%s\t%.3f\n", g, r, c, name, ((n1 * n2 > 0) ? u / (n1 * n2) : 0.5) > "/dev/stderr"
    printf "%s\t%s\t%s\tmann_whitney_p_%s\t%.3g\n", g, r, c, name, pv > "/dev/stderr"
}

END {
    print "id", "genotype", "class", "locus_tag", "gene", "region", "start", "end", "sequence",
          "dG", "pair_start", "pair_end", "dG_shuffled", "dG_excess"
    for (i = 1; i <= n; i++) {
        if (!done[i] || !nsh[i]) { missing++; continue }
        delete tmp
        for (k = 1; k <= nsh[i]; k++) tmp[k] = sh[i, k]
        dsh = median(tmp, nsh[i])
        ex = dgv[i] - dsh
        print id[i], geno[i], cls[i], loc[i], gname[i], reg[i], ws[i], we[i], wseq[i],
              sprintf("%.2f", dgv[i]), pa[i], pb[i], sprintf("%.2f", dsh), sprintf("%.2f", ex)
        key = geno[i] SUBSEP reg[i] SUBSEP cls[i]
        m = ++cnt[key]; val[key, m] = dgv[i]; vex[key, m] = ex
        groups[key] = 1
    }
    if (missing) { printf "%d windows without RNAduplex results\n", missing > "/dev/stderr"; exit 1 }

    print "genotype", "region", "class", "metric", "value" > "/dev/stderr"
    for (key in groups) {
        split(key, p, SUBSEP)
        if (p[3] == "background") continue
        bk = p[1] SUBSEP p[2] SUBSEP "background"
        n1 = cnt[key] + 0; n2 = cnt[bk] + 0
        printf "%s\t%s\t%s\tn\t%d\n", p[1], p[2], p[3], n1 > "/dev/stderr"
        printf "%s\t%s\t%s\tn_background\t%d\n", p[1], p[2], p[3], n2 > "/dev/stderr"
        delete x; delete y
        for (a = 1; a <= n1; a++) x[a] = val[key, a]
        for (b = 1; b <= n2; b++) y[b] = val[bk, b]
        compare(p[1], p[2], p[3], x, n1, y, n2, "dG", 1)
        delete x; delete y
        for (a = 1; a <= n1; a++) x[a] = vex[key, a]
        for (b = 1; b <= n2; b++) y[b] = vex[bk, b]
        compare(p[1], p[2], p[3], x, n1, y, n2, "dG_excess", 0)
    }
}
