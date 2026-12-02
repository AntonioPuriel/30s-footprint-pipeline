# Non-coding RNAs removed before alignment (step 8), from the GFF.
#
# Usage: awk -v types=rRNA,tRNA,ncRNA -v genes=ssrA -v table=contaminants.tsv \
#            -f contaminants.awk annotation.gff > contaminants.bed
#
# Taken: every feature whose type is in `types`, and the `gene` features whose
# name is in `genes`. The second list is for RNAs that the GFF annotates
# only as a gene: in RefSeq NC_000913.3, ssrA (tmRNA) has a `gene` line and a
# CDS for its tag peptide, but no RNA feature.
#
# Every feature becomes one BED line named type_gene_line (e.g. tRNA_metZ_6090),
# unique even when a gene repeats, plus one line of the feature table. Only
# letters, digits, '.', '-' and '_' go into the name: Bowtie2 cuts reference
# names at '|' in its SAM output.
#
#   feature  type  gene  product  note  locus_tag
# The note tells initiator from elongator tRNA-Met: "tRNA-initiator Met(CAU)".

BEGIN {
    FS = OFS = "\t"
    n = split(types, t, ",")
    for (i = 1; i <= n; i++) want_type[t[i]] = 1
    n = split(genes, g, ",")
    for (i = 1; i <= n; i++) if (g[i] != "") want_gene[g[i]] = 1
    print "feature", "type", "gene", "product", "note", "locus_tag" > table
}

function attr(s, key,    a, i, m) {
    m = split(s, a, ";")
    for (i = 1; i <= m; i++) {
        if (index(a[i], key "=") == 1) return substr(a[i], length(key) + 2)
    }
    return ""
}

function clean(s) {
    gsub(/%20/, " ", s)
    gsub(/%2C/, ",", s)
    gsub(/%3B/, ";", s)
    return (s == "" ? "NA" : s)
}

# Windows line ends (a GFF saved on Windows)
{ sub(/$/, "") }

!/^#/ {
    gene = attr($9, "gene")
    if (gene == "") gene = attr($9, "Name")
    by_type = ($3 in want_type)
    by_gene = ($3 == "gene" && (gene in want_gene))
    if (!by_type && !by_gene) next

    locus = attr($9, "locus_tag")
    if (gene == "") gene = (locus == "" ? "NA" : locus)
    type = by_gene ? gene : $3
    safe = gene
    gsub(/[^A-Za-z0-9.-]/, "-", safe)
    name = type "_" safe "_" NR
    print $1, $4 - 1, $5, name, 0, $7
    print name, type, gene, clean(attr($9, "product")), clean(attr($9, "Note")), clean(locus) > table
}
