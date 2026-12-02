# Robustness of steps 16-18 to the random draws (background windows, shuffles,
# G+C-matched sets, STREME hold-out): every summary metric over the seeds.
#
# Usage: awk -v alpha=0.05 -v motifs_out=motif_seed_summary.tsv -f seed_summary.awk \
#            usd_summary.tsv access_summary.tsv start_summary.tsv motif_summary.tsv > seed_summary.tsv
#
# Input: the summaries of every seed, one row per seed and metric, with the seed
# in the first column (lines starting with # are skipped). The file name gives
# the source. For usd, access and start summaries the last two columns are
# metric and value and the columns between the seed and the metric are the key
# (genotype, region or test, group...). motif_summary rows: seed, genotype, set,
# control, rank, consensus, width, sites, evalue, significant, sd_like, au, au_rich.
#
# Output (stdout): source, key (key columns joined by ':'), metric, seeds (with
# a number), seed_1, median, min, max, and for p-values (metric names with _p_ or
# ending in _p) the seeds with p <= alpha (NA for other metrics). Text metrics
# (fitted formulas) are left out.
# motifs_out: per genotype, set and control: seeds run, seeds with at least one
# significant motif, with a significant SD-like motif and with a significant
# A/U-rich motif, the significant consensus of seed 1, and the significant
# consensus found in most seeds with that number of seeds.

BEGIN {
    FS = OFS = "\t"
    if (alpha == "") alpha = 0.05
    if (motifs_out == "") motifs_out = "motif_seed_summary.tsv"
}

FNR == 1 {
    source = FILENAME
    sub(/.*\//, "", source)
    sub(/\.tsv$/, "", source)
}

/^#/ || $0 == "" { next }

source == "motif_summary" {
    key = $2 ":" $3 ":" $4
    seed = $1
    if (!((key, seed) in mrun)) {
        mrun[key, seed] = 1
        mseeds[key]++
    }
    if (!(key in mseen)) { mseen[key] = 1; mkeys[++nm] = key }
    if ($10 == "yes") {
        if (!((key, seed) in msig)) { msig[key, seed] = 1; n_sig[key]++ }
        if ($11 == "yes" && !((key, seed) in msd)) { msd[key, seed] = 1; n_sd[key]++ }
        if ($13 == "yes" && !((key, seed) in mau)) { mau[key, seed] = 1; n_au[key]++ }
        if (seed == 1) s1[key] = (key in s1) ? s1[key] "," $6 : $6
        if (!((key, seed, $6) in mcons)) {
            mcons[key, seed, $6] = 1
            ccount[key, $6]++
            if (!((key, $6) in cseen)) { cseen[key, $6] = 1; clist[key] = (key in clist) ? clist[key] SUBSEP $6 : $6 }
        }
    }
    next
}

{
    key = $2
    for (i = 3; i <= NF - 2; i++) key = key ":" $i
    id = source SUBSEP key SUBSEP $(NF - 1)
    if (!(id in seen)) { seen[id] = 1; ids[++n] = id }
    if ($NF !~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/) {      # NA, empty or text
        if ($NF != "NA" && $NF != "") text[id] = 1
        next
    }
    count[id]++
    vals[id, count[id]] = $NF + 0
    if ($1 == 1) first[id] = $NF
}

function median_of(id,    i, m, a) {
    m = count[id]
    for (i = 1; i <= m; i++) a[i] = vals[id, i]
    asort(a)
    return (m % 2) ? a[(m + 1) / 2] : (a[m / 2] + a[m / 2 + 1]) / 2
}

END {
    print "source", "key", "metric", "seeds", "seed_1", "median", "min", "max", "seeds_p_le_" alpha
    for (j = 1; j <= n; j++) {
        id = ids[j]
        split(id, part, SUBSEP)
        m = count[id] + 0
        if (m == 0 && (id in text)) continue   # fitted formulas: not a number to compare
        if (m == 0) {
            print part[1], part[2], part[3], 0, "NA", "NA", "NA", "NA", "NA"
            continue
        }
        lo = hi = vals[id, 1]
        below = 0
        for (i = 1; i <= m; i++) {
            v = vals[id, i]
            if (v < lo) lo = v
            if (v > hi) hi = v
            if (v <= alpha) below++
        }
        is_p = (part[3] ~ /_p_/ || part[3] ~ /_p$/)
        print part[1], part[2], part[3], m, ((id in first) ? first[id] : "NA"),
              sprintf("%.4g", median_of(id)), sprintf("%.4g", lo), sprintf("%.4g", hi), (is_p ? below : "NA")
    }

    print "genotype", "set", "control", "seeds", "seeds_significant", "seeds_sd_like", "seeds_au_rich",
          "seed_1_significant", "most_frequent", "most_frequent_seeds" > motifs_out
    for (j = 1; j <= nm; j++) {
        key = mkeys[j]
        best = "NA"; best_n = 0
        if (key in clist) {
            nc = split(clist[key], cons, SUBSEP)
            for (c = 1; c <= nc; c++)
                if (ccount[key, cons[c]] > best_n) { best_n = ccount[key, cons[c]]; best = cons[c] }
        }
        split(key, kp, ":")
        print kp[1], kp[2], kp[3], mseeds[key] + 0, n_sig[key] + 0, n_sd[key] + 0, n_au[key] + 0,
              ((key in s1) ? s1[key] : "none"), best, best_n > motifs_out
    }
}
