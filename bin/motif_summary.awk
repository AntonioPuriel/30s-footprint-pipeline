# Table of the motifs found by STREME (step 18).
#
# Usage: awk -v evalue=0.05 -f motif_summary.awk streme/*/streme.txt > motif_summary.tsv
#
# Each input is streme/<genotype>.<set>.<control>/streme.txt, control being
# background, background_gc or shuffled (see motif_sets.awk).
# Output: genotype, set, control, rank, consensus, width, sites (number of
# primary sequences with the motif), E-value, significant (E <= evalue),
# sd_like (the consensus holds AGGA, GGAG or GAGG, the core of the
# Shine-Dalgarno), au (mean probability of A or U over the motif columns) and
# au_rich (au >= 0.65: standby or bS1-like motifs; also the cutting bias of
# the MNase, step 3 of the proposal).

BEGIN {
    FS = "[ \t]+"; OFS = "\t"
    if (evalue == "") evalue = 0.05
    print "genotype", "set", "control", "rank", "consensus", "width", "sites", "evalue", "significant", "sd_like", "au", "au_rich"
}

{ sub(/\r$/, "") }

FNR == 1 {
    flush()
    name = FILENAME; sub(/\/streme\.txt$/, "", name); sub(/.*\//, "", name)
    nf = split(name, q, ".")
    control = q[nf]; set = q[nf - 1]; genotype = q[1]
    for (i = 2; i < nf - 1; i++) genotype = genotype "." q[i]
}

/^MOTIF / {
    flush()
    rank = $2; consensus = $2; sub(/-.*/, "", rank); sub(/^[0-9]+-/, "", consensus)
    next
}

/^letter-probability matrix:/ {
    for (i = 1; i <= NF; i++) {
        if ($i == "w=") width = $(i + 1)
        if ($i == "nsites=") sites = $(i + 1)
        if ($i == "E=") e = $(i + 1)
    }
    rows = 0; au_sum = 0; in_matrix = 1
    next
}

in_matrix && /^[ \t]*[0-9.]+[ \t]+[0-9.]+[ \t]+[0-9.]+[ \t]+[0-9.]+[ \t]*$/ {
    sub(/^[ \t]+/, ""); split($0, v, /[ \t]+/)
    au_sum += v[1] + v[4]; rows++
    next
}

in_matrix { emit() }

END { flush() }

function flush() { if (in_matrix) emit() }

function emit(    au, sd) {
    in_matrix = 0
    if (rows == 0) return
    au = au_sum / rows
    sd = (consensus ~ /AGGA|GGAG|GAGG/) ? "yes" : "no"
    print genotype, set, control, rank, consensus, width, sites, e, (e + 0 <= evalue ? "yes" : "no"), sd, sprintf("%.2f", au), (au >= 0.65 ? "yes" : "no")
    rows = 0
}
