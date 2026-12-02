# Shuffled copies of the step 16 windows, the composition control.
#
# Usage: awk -v shuffles=20 -v probe=GAUCACCUCCUUA -v seed=1 -f usd_shuffle.awk windows.tsv \
#        | RNAduplex > shuffled.txt
#
# For each window of usd_windows.awk, `shuffles` copies with its bases in a
# random order (same length and composition, any SD-like motif broken), each
# written as an RNAduplex pair with the probe: >id#k, sequence, probe.

BEGIN { FS = "\t"; if (shuffles == "") shuffles = 20; if (seed == "") seed = 1; srand(seed) }

{
    len = length($9)
    for (k = 1; k <= shuffles; k++) {
        for (i = 1; i <= len; i++) b[i] = substr($9, i, 1)
        for (i = len; i > 1; i--) { j = 1 + int(rand() * i); t = b[i]; b[i] = b[j]; b[j] = t }
        s = ""
        for (i = 1; i <= len; i++) s = s b[i]
        print ">" $1 "#" k
        print s
        print probe
    }
}
