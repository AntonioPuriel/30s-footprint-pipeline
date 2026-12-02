# Reads around start codons (step 14), from `bedtools intersect -s -wa -wb`
# of the aligned reads (bamtobed, 6 columns) with the start windows
# (start_windows.awk, 7 columns).
#
# Usage: ... | awk -v sample=S -v subunit=30S -v genotype=WT \
#                  -v up=300 -v down=100 -v prefix=S -f read_table.awk
#
# Offsets are relative to the first base of the start codon (0), negative
# upstream, on the strand of the gene. A read overlapping two windows (close
# or overlapping genes) is reported once for each.
#
# Regions (definitions of the 30S-seq preprint, from the read ends):
#   Start     the read contains the whole start codon (5' <= 0 and 3' >= +2)
#   ORF       the read starts inside the ORF (5' > 0)
#   PreStart  3' end between -19 and +1
#   FarUTR    3' end at -20 or further upstream (within the window: no TSS used)
#
# Writes:
#   <prefix>.reads_at_starts.tsv  sample, locus_tag, gene, end5, end3, length, region
#   <prefix>.gene_regions.tsv     reads per gene and region
#   <prefix>.metagene_5p.tsv      reads per footprint length and 5' end offset
#   <prefix>.metagene_3p.tsv      reads per footprint length and 3' end offset
#   <prefix>.ends_2d.tsv          reads per (5' end offset, 3' end offset)
# The three metagene tables keep only ends inside the window (-up..+down).

BEGIN {
    FS = OFS = "\t"
    reads   = prefix ".reads_at_starts.tsv"
    regions = prefix ".gene_regions.tsv"
    m5      = prefix ".metagene_5p.tsv"
    m3      = prefix ".metagene_3p.tsv"
    m2      = prefix ".ends_2d.tsv"
    print "sample", "locus_tag", "gene", "end5", "end3", "length", "region" > reads
    nregion = split("FarUTR PreStart Start ORF", region_names, " ")
}

{
    # read: $1-$6 (chrom, start, end, name, mapq, strand)
    # window: $7-$13 (chrom, start, end, gene, start codon, strand, locus_tag)
    rstart = $2; rend = $3
    gene = $10; p0 = $11; gstrand = $12; locus = $13
    if (gstrand == "+") {
        e5 = rstart - p0
        e3 = (rend - 1) - p0
    }
    else {
        e5 = p0 - (rend - 1)
        e3 = p0 - rstart
    }
    len = rend - rstart

    if (e5 <= 0 && e3 >= 2)  region = "Start"
    else if (e5 > 0)         region = "ORF"
    else if (e3 >= -19)      region = "PreStart"
    else                     region = "FarUTR"

    print sample, locus, gene, e5, e3, len, region > reads

    gkey = locus SUBSEP gene
    if (!(gkey in seen)) { seen[gkey] = 1; ngene++; genes[ngene] = gkey }
    count[gkey, region]++
    total[region]++
    nreads++

    in5 = (e5 >= -up && e5 <= down)
    in3 = (e3 >= -up && e3 <= down)
    if (in5) c5[len, e5]++
    if (in3) c3[len, e3]++
    if (in5 && in3) c2[e5, e3]++
}

END {
    printf "sample\tsubunit\tgenotype\tlocus_tag\tgene" > regions
    for (r = 1; r <= nregion; r++) printf "\t%s", region_names[r] > regions
    printf "\n" > regions
    for (i = 1; i <= ngene; i++) {
        split(genes[i], g, SUBSEP)
        printf "%s\t%s\t%s\t%s\t%s", sample, subunit, genotype, g[1], g[2] > regions
        for (r = 1; r <= nregion; r++) printf "\t%d", count[genes[i], region_names[r]] > regions
        printf "\n" > regions
    }

    print "sample", "subunit", "genotype", "length", "offset", "reads" > m5
    for (k in c5) { split(k, a, SUBSEP); print sample, subunit, genotype, a[1], a[2], c5[k] > m5 }
    print "sample", "subunit", "genotype", "length", "offset", "reads" > m3
    for (k in c3) { split(k, a, SUBSEP); print sample, subunit, genotype, a[1], a[2], c3[k] > m3 }
    print "sample", "subunit", "genotype", "end5", "end3", "reads" > m2
    for (k in c2) { split(k, a, SUBSEP); print sample, subunit, genotype, a[1], a[2], c2[k] > m2 }

    # Summary for the step report, on stdout
    printf "%s\treads_in_windows\t%d\n", sample, nreads
    printf "%s\tgenes_with_reads\t%d\n", sample, ngene
    for (r = 1; r <= nregion; r++) printf "%s\treads_%s\t%d\n", sample, region_names[r], total[region_names[r]]
}
