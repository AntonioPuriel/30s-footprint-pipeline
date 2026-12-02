# Windows around the annotated start codons (step 14).
#
# Usage: awk -v up=300 -v down=100 -f start_windows.awk chrom.sizes annotation.gff
#
# One window per CDS (CDS lines grouped by their ID: split CDS such as prfB
# keep the start of their first segment). Position 0 is the first base of the
# start codon (the P site of the initiating ribosome); upstream is negative.
#
# Output (BED, 0-based, half-open), one line per CDS:
#   chrom  start  end  gene  start_codon_0based  strand  locus_tag

BEGIN { FS = OFS = "\t" }

function attr(s, key,    a, i, n) {
    n = split(s, a, ";")
    for (i = 1; i <= n; i++) {
        if (index(a[i], key "=") == 1) return substr(a[i], length(key) + 2)
    }
    return ""
}

# Windows line ends (a GFF saved on Windows)
{ sub(/$/, "") }

# First file: chromosome sizes
FNR == NR { size[$1] = $2; next }

!/^#/ && $3 == "CDS" {
    id = attr($9, "ID")
    if (id == "") id = $1 ":" $4 "-" $5 ":" $7
    key = $1 SUBSEP id
    if (!(key in strand)) {
        n++
        order[n] = key
        chrom[key] = $1
        strand[key] = $7
        locus[key] = attr($9, "locus_tag")
        gene[key] = attr($9, "gene")
        if (locus[key] == "") locus[key] = id
        if (gene[key] == "") gene[key] = locus[key]
        lo[key] = $4
        hi[key] = $5
    }
    else {
        if ($4 < lo[key]) lo[key] = $4
        if ($5 > hi[key]) hi[key] = $5
    }
}

END {
    for (i = 1; i <= n; i++) {
        k = order[i]
        if (strand[k] == "+") {
            p0 = lo[k] - 1
            s = p0 - up
            e = p0 + down + 1
        }
        else {
            p0 = hi[k] - 1
            s = p0 - down
            e = p0 + up + 1
        }
        if (s < 0) s = 0
        if ((chrom[k] in size) && e > size[chrom[k]]) e = size[chrom[k]]
        print chrom[k], s, e, gene[k], p0, strand[k], locus[k]
    }
}
