# Strength of the reference uRBS in another genotype (step 15, genotype comparison).
#
# Usage:
#   { zcat 30S_WT.reads_at_starts.tsv.gz   | sed 's/^/ref\t/'
#     zcat 30S_rbfA.reads_at_starts.tsv.gz | sed 's/^/mut\t/'; } \
#   | awk -v reference=WT -v genotype=rbfA -v min_reads=10 \
#         -f compare_sites.awk WT.urbs_sites.tsv - > rbfA.site_comparison.tsv
#
# First input: the uRBS table of the reference genotype (call_urbs.awk); the
# sites with uRBS_fdr = yes are compared. Second input: the 30S per-read tables
# of step 14 of the reference and of the other genotype, each line led by ref
# or mut: tag, sample, locus_tag, gene, end5, end3, length, region.
#
# The sites keep the coordinates found in the reference, so the shallow
# libraries of the mutants are not called again. In each genotype, per site:
#   site     upstream reads (FarUTR, PreStart) whose midpoint falls in the site,
#            as in call_urbs.awk
#   start    reads with the whole start codon (region Start)
#   window   all 30S reads of the start window of the gene (step 14)
# Two measures, both independent of library depth:
#   site / Start    the measure of the 30S-seq rule. It also moves when the
#                   genotype changes the 30S signal on the start codon.
#   site / window   the share of the gene's 30S reads that sit on the site;
#                   it does not depend on the Start reads.
# If both move together the site changed; if only site / Start moves, the
# change comes from the start codon.
# log2_*: log2 of (mutant ratio / reference ratio), 0.5 added to each count.
# p_*: Fisher's exact test on the 2x2 table (site, rest) x (reference, mutant).
# There are no replicates: the p-values of single sites are descriptive and
# ignore biological variation. The summary gives, per measure, the sites with
# at least min_reads mutant reads in the 2x2 row, how many go down or up, a
# two-sided sign test over them, and the pooled ratios.
#
# Output (stdout): one line per site. Summary (stderr): genotype<TAB>metric<TAB>value.

BEGIN {
    FS = OFS = "\t"
    if (min_reads == "") min_reads = 10
    logf[0] = 0; nlogf = 0
}

# log(n!), extended as needed
function lf(n,    i) {
    for (i = nlogf + 1; i <= n; i++) logf[i] = logf[i - 1] + log(i)
    if (n > nlogf) nlogf = n
    return logf[n]
}

# Fisher's exact test, two-sided, of the 2x2 table a b / c d
function fisher(a, b, c, d,    n, r1, c1, lo, hi, x, k, p0, p, s) {
    r1 = a + b; c1 = a + c; n = a + b + c + d
    if (n == 0) return 1
    k = lf(r1) + lf(n - r1) + lf(c1) + lf(n - c1) - lf(n)
    p0 = k - lf(a) - lf(b) - lf(c) - lf(d)
    lo = (c1 - (n - r1) > 0) ? c1 - (n - r1) : 0
    hi = (r1 < c1) ? r1 : c1
    s = 0
    for (x = lo; x <= hi; x++) {
        p = k - lf(x) - lf(r1 - x) - lf(c1 - x) - lf(n - r1 - c1 + x)
        # terms below e^-700 add nothing; skipping them avoids gawk's exp() underflow
        # warning, which would land in the metrics file (stderr)
        if (p <= p0 + 1e-7 && p > -700) s += exp(p)
    }
    return (s > 1) ? 1 : s
}

# Two-sided sign test: k of n sites down
function sign_test(k, n,    m, i, s, t) {
    if (n == 0) return 1
    m = (k < n - k) ? k : n - k
    s = 0
    for (i = 0; i <= m; i++) {
        t = lf(n) - lf(i) - lf(n - i) - n * log(2)
        if (t > -700) s += exp(t)
    }
    s *= 2
    return (s > 1) ? 1 : s
}

function log2(x) { return log(x) / log(2) }

# First file: reference sites with uRBS_fdr = yes
FNR == NR {
    if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
    if ($col["uRBS_fdr"] != "yes") next
    n++
    locus[n] = $col["locus_tag"]; gene[n] = $col["gene"]
    sl[n] = $col["site_start"]; sr[n] = $col["site_end"]; reg[n] = $col["region"]
    want[$col["locus_tag"]] = 1
    next
}

# Header lines of the read tables
$2 == "sample" { next }

{
    t = $1; l = $3
    if (!(l in want)) next
    win[t, l]++
    if ($8 == "Start") { start[t, l]++; next }
    if ($8 != "FarUTR" && $8 != "PreStart") next
    mid = $5 + int(($6 - $5) / 2)
    nmid[t, l, mid]++
}

END {
    print "reference", "genotype", "locus_tag", "gene", "site_start", "site_end", "region",
          "ref_site", "ref_start", "ref_window", "mut_site", "mut_start", "mut_window",
          "log2_site_start", "log2_site_window", "p_site_start", "p_site_window"
    for (i = 1; i <= n; i++) {
        l = locus[i]
        rs = 0; ms = 0
        for (x = sl[i]; x <= sr[i]; x++) { rs += nmid["ref", l, x]; ms += nmid["mut", l, x] }
        rst = start["ref", l] + 0; mst = start["mut", l] + 0
        rw = win["ref", l] + 0;    mw = win["mut", l] + 0
        l2s = log2(((ms + 0.5) / (mst + 0.5)) / ((rs + 0.5) / (rst + 0.5)))
        l2w = log2(((ms + 0.5) / (mw - ms + 0.5)) / ((rs + 0.5) / (rw - rs + 0.5)))
        ps = fisher(rs, rst, ms, mst)
        pw = fisher(rs, rw - rs, ms, mw - ms)
        printf "%s\t%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.3f\t%.3f\t%.3g\t%.3g\n",
            reference, genotype, l, gene[i], sl[i], sr[i], reg[i],
            rs, rst, rw, ms, mst, mw, l2s, l2w, ps, pw

        # sites with enough mutant reads for each measure
        if (ms + mst >= min_reads && l2s != 0) {
            ns++; if (l2s < 0) ds++
            prs += rs; prst += rst; pms += ms; pmst += mst
            if (ps < 0.05) { sig_s++; if (l2s < 0) sig_sd++ }
        }
        if (mw >= min_reads && l2w != 0) {
            nw++; if (l2w < 0) dw++
            pws += rs; pwr += rw - rs; pwm += ms; pwmr += mw - ms
            if (pw < 0.05) { sig_w++; if (l2w < 0) sig_wd++ }
        }
    }
    printf "%s\treference\t%s\n", genotype, reference > "/dev/stderr"
    printf "%s\treference_sites\t%d\n", genotype, n > "/dev/stderr"
    printf "%s\tsite_start_sites\t%d\n", genotype, ns > "/dev/stderr"
    printf "%s\tsite_start_down\t%d\n", genotype, ds > "/dev/stderr"
    printf "%s\tsite_start_up\t%d\n", genotype, ns - ds > "/dev/stderr"
    printf "%s\tsite_start_sign_p\t%.3g\n", genotype, sign_test(ds, ns) > "/dev/stderr"
    printf "%s\tsite_start_pooled_ref\t%.3f\n", genotype, ((prst > 0) ? prs / prst : 0) > "/dev/stderr"
    printf "%s\tsite_start_pooled_mut\t%.3f\n", genotype, ((pmst > 0) ? pms / pmst : 0) > "/dev/stderr"
    printf "%s\tsite_start_fisher_p05\t%d\n", genotype, sig_s > "/dev/stderr"
    printf "%s\tsite_start_fisher_p05_down\t%d\n", genotype, sig_sd > "/dev/stderr"
    printf "%s\tsite_window_sites\t%d\n", genotype, nw > "/dev/stderr"
    printf "%s\tsite_window_down\t%d\n", genotype, dw > "/dev/stderr"
    printf "%s\tsite_window_up\t%d\n", genotype, nw - dw > "/dev/stderr"
    printf "%s\tsite_window_sign_p\t%.3g\n", genotype, sign_test(dw, nw) > "/dev/stderr"
    printf "%s\tsite_window_pooled_ref\t%.4f\n", genotype, ((pwr > 0) ? pws / pwr : 0) > "/dev/stderr"
    printf "%s\tsite_window_pooled_mut\t%.4f\n", genotype, ((pwmr > 0) ? pwm / pwmr : 0) > "/dev/stderr"
    printf "%s\tsite_window_fisher_p05\t%d\n", genotype, sig_w > "/dev/stderr"
    printf "%s\tsite_window_fisher_p05_down\t%d\n", genotype, sig_wd > "/dev/stderr"
}
