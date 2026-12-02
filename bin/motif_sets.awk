# Sequence sets for motif discovery (step 18), from the windows of step 16.
#
# Usage: awk -v min_seqs=20 -v matched=5 -v seed=1 -f motif_sets.awk usd_sites.tsv > motif_sets.tsv
#
# For each genotype, three sets of sites:
#   uRBS_fdr   uRBS that pass the empirical FDR (step 15), both regions
#   FarUTR     every site tested in the FarUTR (uRBS_fdr, uRBS and the others)
#   PreStart   every site tested in the PreStart region
# and two backgrounds for each set (no window of either overlaps a tested site):
#   control      the background windows drawn for its sites in step 16: same
#                length and region, other places of the tested 5' regions
#   control_gc   the same, also matched for composition: for each site, in a
#                random order, the `matched` windows of the genotype with the
#                same region and length and the closest G+C, each used once
# STREME also shuffles the sites (dinucleotides kept): a third control.
#
# Writes <genotype>.<set>.primary.fa, .control.fa and .control_gc.fa (RNA) for
# the sets with at least `min_seqs` sites.
# Output (stdout): genotype, set, sites, background, background_gc, mean G+C
# of the sites and of both backgrounds, run (yes/no).

BEGIN {
    FS = OFS = "\t"
    if (min_seqs == "") min_seqs = 20
    if (matched == "") matched = 5
    if (seed == "") seed = 1
    srand(seed)
}

{ sub(/\r$/, "") }

FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }

{
    id = $col["id"]; g = $col["genotype"]; c = $col["class"]
    r = $col["region"]; s = $col["sequence"]; len = length(s)
    genotypes[g] = 1
    if (c == "background") {
        site = id; sub(/_bg[0-9]+$/, "", site)
        nb[site]++; bid[site, nb[site]] = id; bseq[site, nb[site]] = s
        # pool for the composition-matched background
        key = g SUBSEP r SUBSEP len
        p = ++np[key]; pid[key, p] = id; pseq[key, p] = s; pgc[key, p] = gc(s)
        next
    }
    k = ++ns[g]; sid[g, k] = id; sseq[g, k] = s; scls[g, k] = c; sreg[g, k] = r
}

function gc(x,    n) { n = gsub(/[GC]/, "&", x); return length(x) ? n / length(x) : 0 }

function in_set(set, g, k) {
    if (set == "uRBS_fdr") return scls[g, k] == "uRBS_fdr"
    return sreg[g, k] == set
}

END {
    print "genotype", "set", "sites", "background", "background_gc", "gc_sites", "gc_background", "gc_background_gc", "run"
    nsets = split("uRBS_fdr FarUTR PreStart", sets, " ")
    for (g in genotypes) {
        for (t = 1; t <= nsets; t++) {
            set = sets[t]
            n = 0; m = 0; mg = 0; gs = 0; gb = 0; gbg = 0
            for (k = 1; k <= ns[g]; k++) if (in_set(set, g, k)) { n++; pick[n] = k }
            run = (n >= min_seqs) ? "yes" : "no"
            if (run == "yes") {
                pf = g "." set ".primary.fa"; cf = g "." set ".control.fa"; mf = g "." set ".control_gc.fa"
                printf "" > pf; printf "" > cf; printf "" > mf
                # sites in a random order, so no site gets the best matches first by position
                for (i = n; i > 1; i--) { j = int(rand() * i) + 1; tmp = pick[i]; pick[i] = pick[j]; pick[j] = tmp }
                delete used
                for (i = 1; i <= n; i++) {
                    k = pick[i]; x = sid[g, k]; seq = sseq[g, k]
                    print ">" x > pf; print seq > pf; gs += gc(seq)
                    for (j = 1; j <= nb[x]; j++) {
                        print ">" bid[x, j] > cf; print bseq[x, j] > cf; gb += gc(bseq[x, j]); m++
                    }
                    key = g SUBSEP sreg[g, k] SUBSEP length(seq); target = gc(seq)
                    for (j = 1; j <= matched; j++) {
                        best = 0; bd = 2
                        for (p = 1; p <= np[key]; p++) {
                            if ((key, p) in used) continue
                            d = pgc[key, p] - target; if (d < 0) d = -d
                            if (d < bd) { bd = d; best = p }
                        }
                        if (!best) break
                        used[key, best] = 1
                        print ">" pid[key, best] > mf; print pseq[key, best] > mf; gbg += pgc[key, best]; mg++
                    }
                }
                close(pf); close(cf); close(mf)
            }
            else for (i = 1; i <= n; i++) {
                k = pick[i]; x = sid[g, k]; gs += gc(sseq[g, k])
                for (j = 1; j <= nb[x]; j++) { gb += gc(bseq[x, j]); m++ }
            }
            print g, set, n, m, mg, fmt(gs, n), fmt(gb, m), fmt(gbg, mg), run
        }
    }
}

function fmt(sum, count) { return count ? sprintf("%.3f", sum / count) : "NA" }
