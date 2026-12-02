# Reads per non-coding RNA feature (step 8).
#
# Usage: ... | awk -v sample=S -v subunit=30S -v genotype=WT \
#                  -f ncrna_counts.awk contaminants.tsv -
#
# First input: the feature table of contaminants.awk. Second input (stdin):
# the reference name of every aligned read, one per line (column 3 of the
# SAM). bedtools getfasta -s adds the strand to the names, as in
# "tRNA_metZ_123(+)": it is removed here.
#
# Output: sample  subunit  genotype  feature  type  gene  product  note  reads

BEGIN {
    FS = OFS = "\t"
    print "sample", "subunit", "genotype", "feature", "type", "gene", "product", "note", "reads"
}

FNR == NR {
    if (FNR > 1) { type[$1] = $2; gene[$1] = $3; product[$1] = $4; note[$1] = $5 }
    next
}

{
    name = $1
    sub(/\([+-]\)$/, "", name)
    reads[name]++
}

END {
    for (f in reads) {
        print sample, subunit, genotype, f,
              (f in type ? type[f] : "NA"), (f in gene ? gene[f] : "NA"),
              (f in product ? product[f] : "NA"), (f in note ? note[f] : "NA"), reads[f]
    }
}
