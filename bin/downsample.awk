# Random subsample of the per-read tables of step 14, for the rarefaction of
# step 15: the reference genotype brought to the depth of another one.
#
# Usage:
#   { zcat 30S.reads_at_starts.tsv.gz | sed 's/^/30S\t/'
#     zcat 70S.reads_at_starts.tsv.gz | sed 's/^/70S\t/'; } \
#   | awk -v p30=0.063 -v p70=0.32 -v seed=1 -f downsample.awk > subsample.tsv
#
# Each read is kept with probability p30 (30S) or p70 (70S): the ratio of the
# aligned reads of the two libraries. Header lines are passed through.

BEGIN { FS = OFS = "\t"; srand(seed) }

$2 == "sample" { print; next }

{ if (rand() < (($1 == "30S") ? p30 : p70)) print }
