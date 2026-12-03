# Orthologs of the query genes in one genome of the panel (step 19), as
# reciprocal best hits of DIAMOND, and the sequence upstream of the start codon
# of each ortholog.
#
# Usage: awk -v accession=GCF_... -v upstream=420 -v min_cover=0.5 \
#            -f ortholog_upstream.awk query.gff subject.gff forward.tsv reverse.tsv subject.fna > orthologs.tsv
#
# Inputs:
#   1. query.gff, 2. subject.gff: NCBI GFF3 of the query (E. coli) and of the
#      other genome. Each protein_id is tied to the locus_tag of its CDS and,
#      for the subject, to its start codon. A protein_id shared by several loci
#      (identical paralogs) is left out: its ortholog is ambiguous.
#   3. forward.tsv: DIAMOND blastp of the query proteins against the subject,
#      4. reverse.tsv: the reverse search. Both in --outfmt 6 with
#      qseqid sseqid pident length qlen slen evalue bitscore.
#   5. subject.fna: the subject genome (FASTA, sequences named as in its GFF).
# A hit counts when it covers at least min_cover of both proteins. Reciprocal
# best hit: the best hit (bitscore) of the query protein has the query protein
# as its own best hit.
#
# Output (stdout): accession query_locus ortholog_locus pident chrom strand
#   start_codon (0-based first base) upstream (RNA, 5'->3' on the strand of the
#   ortholog, offsets -upstream..+2 of the first base of the start codon; N
#   where the sequence ends).
# Summary (stderr): accession<TAB>metric<TAB>value.

BEGIN {
    FS = OFS = "\t"
    if (upstream == "") upstream = 420
    if (min_cover == "") min_cover = 0.5
    comp["A"] = "U"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
}

{ sub(/\r$/, "") }

function attr(s, key,    a, i, n) {
    n = split(s, a, ";")
    for (i = 1; i <= n; i++) if (index(a[i], key "=") == 1) return substr(a[i], length(key) + 2)
    return ""
}

# GFF CDS rows: protein -> locus (and, for the subject, place of the start codon)
function cds(which,    p, l) {
    if (/^#/ || $3 != "CDS") return
    p = attr($9, "protein_id"); l = attr($9, "locus_tag")
    if (p == "" || l == "") return
    if ((which, p) in locus && locus[which, p] != l) { ambiguous[which, p] = 1; return }
    locus[which, p] = l
    if (which == "s") {
        chrom[l] = $1; strand[l] = $7
        # multi-part CDS: the start codon is at the 5' end of the first part
        if ($7 == "+" && (!(l in left) || $4 < left[l])) left[l] = $4
        if ($7 == "-" && (!(l in right) || $5 > right[l])) right[l] = $5
    }
}
FILENAME == ARGV[1] { cds("q"); next }
FILENAME == ARGV[2] { cds("s"); next }

# DIAMOND hits: best per protein, above the coverage
function hit(dir,    q, s) {
    if ($4 / $5 < min_cover || $4 / $6 < min_cover) return
    q = $1; s = $2
    if (!((dir, q) in best_score) || $8 > best_score[dir, q]) {
        best_score[dir, q] = $8; best[dir, q] = s; ident[dir, q] = $3
    }
}
FILENAME == ARGV[3] { hit("f"); next }
FILENAME == ARGV[4] { hit("r"); next }

# Subject genome, kept line by line
FILENAME == ARGV[5] {
    if (/^>/) { c = substr($1, 2); sub(/ .*/, "", c); nl[c] = 0; next }
    k = ++nl[c]
    gline[c, k] = toupper($0)
    if (k == 1) llen[c] = length($0)
    glen[c] += length($0)
    next
}

function genome(c, from, len,    first, last, k, s) {
    if (len < 1) return ""
    first = int((from - 1) / llen[c]) + 1
    last = int((from + len - 2) / llen[c]) + 1
    if (last > nl[c]) last = nl[c]
    s = ""
    for (k = first; k <= last; k++) s = s gline[c, k]
    return substr(s, from - (first - 1) * llen[c], len)
}

# Bases of 1-based positions from..from+len-1, N outside the sequence
function padded(c, from, len,    lead, tail, s, i) {
    lead = ""; tail = ""
    while (from < 1 && len > 0) { lead = lead "N"; from++; len-- }
    while (len > 0 && from + len - 1 > glen[c]) { tail = tail "N"; len-- }
    s = lead genome(c, from, len) tail
    return s
}

function rna_strand(s, st,    i, out, b) {
    if (st == "+") { gsub(/T/, "U", s); return s }
    out = ""
    for (i = length(s); i >= 1; i--) { b = substr(s, i, 1); out = out ((b in comp) ? comp[b] : "N") }
    return out
}

END {
    nq = 0; nrbh = 0
    for (key in best) {
        split(key, kk, SUBSEP)
        if (kk[1] != "f") continue
        qp = kk[2]; sp = best[key]
        nq++
        if (!(("r", sp) in best) || best["r", sp] != qp) continue
        if (("q", qp) in ambiguous || ("s", sp) in ambiguous) { namb++; continue }
        if (!(("q", qp) in locus) || !(("s", sp) in locus)) { nmiss++; continue }
        ql = locus["q", qp]; sl = locus["s", sp]
        if (ql in done) continue
        done[ql] = 1
        c = chrom[sl]
        if (!(c in nl)) { nnoseq++; continue }
        nrbh++
        if (strand[sl] == "+") { s0 = left[sl] - 1;  from = s0 + 1 - upstream }
        else                   { s0 = right[sl] - 1; from = s0 + 1 - 2 }
        seq = rna_strand(padded(c, from, upstream + 3), strand[sl])
        print accession, ql, sl, ident[key], c, strand[sl], s0, seq
    }
    printf "%s\tquery_proteins_with_hit\t%d\n", accession, nq > "/dev/stderr"
    printf "%s\torthologs\t%d\n", accession, nrbh > "/dev/stderr"
    printf "%s\tambiguous_paralogs\t%d\n", accession, namb + 0 > "/dev/stderr"
    printf "%s\tno_locus\t%d\n", accession, nmiss + 0 > "/dev/stderr"
    printf "%s\tno_sequence\t%d\n", accession, nnoseq + 0 > "/dev/stderr"
}
