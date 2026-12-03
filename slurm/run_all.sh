#!/bin/bash
#SBATCH --job-name=footprint
#SBATCH --partition=standard
#SBATCH --account=uppa
#SBATCH --cpus-per-task=2
#SBATCH --mem=4000M
#SBATCH --time=24:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=run_all-%j.out
#SBATCH --error=run_all-%j.err

# One launch for everything on Pyrene: download the data and the reference,
# inspect the reads, check the environment, run (or resume) the pipeline and
# write a short report.
#
# Layout of the project folder (BASE):
#   repo/             git clone of this repository
#   run_params.yaml   parameters of the run (created on the first launch)
#   data/             FASTQ, reference and read inspection
#   results/          pipeline output, run_all_report.txt
#   work/             Nextflow work directory
#
# Launch from BASE:
#   cd /work/$USER/30s-footprint-pipeline
#   sbatch --mail-user=<your address> repo/slurm/run_all.sh
#
# The first launch stops after the read inspection if run_params.yaml has no
# adapter: read data/read_inspection.txt, fill it in and launch again.

set +eu
. /etc/profile.d/modules.sh
module load git/2.19.2 bioconda-tools/3
source activate "$HOME/envs/nextflow"
set -euo pipefail

BASE="${SLURM_SUBMIT_DIR:-$PWD}"
REPO="$BASE/repo"
DATA="$BASE/data"
ENV="$HOME/envs/footprint"
QUOTA_WARN_GB=900          # hidden quota of ~1 TB on /work/$USER
PROJECT_MAX_GB=30          # planned ceiling for this project
export NXF_OPTS='-Xms512m -Xmx3g'

REFERENCE_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2
REFERENCE=GCF_000005845.2_ASM584v2
TSS_URL=https://regulondb.ccg.unam.mx/media/raw/gff3/PromoterSet.gff3

cd "$BASE"
echo "== $(date '+%F %T') run_all.sh, job ${SLURM_JOB_ID:-local}, in $BASE"
echo "repository: $(cd "$REPO" && git rev-parse --short HEAD) ($(cd "$REPO" && git rev-parse --abbrev-ref HEAD))"

# ---- Disk ----
used=$(du -s --block-size=1G /work/$USER | cut -f1)
project=$(du -s --block-size=1G "$BASE" | cut -f1)
echo "disk: /work/$USER ${used} GB, this project ${project} GB"
if [ "$used" -ge "$QUOTA_WARN_GB" ]; then
    echo "STOP: /work/$USER uses ${used} GB, close to the ~1 TB quota" >&2
    exit 1
fi
if [ "$project" -ge "$PROJECT_MAX_GB" ]; then
    echo "WARNING: the project uses ${project} GB, above the planned ${PROJECT_MAX_GB} GB (clean work/ when the run is done)" >&2
fi

# ---- Environment ----
for tool in cutadapt bowtie2 samtools bedtools bedGraphToBigWig RNAduplex; do
    if [ ! -x "$ENV/bin/$tool" ]; then
        echo "STOP: $tool missing from $ENV. Create or update the environment as written in conf/pyrene.config" >&2
        exit 1
    fi
done
echo "environment $ENV: cutadapt $("$ENV/bin/cutadapt" --version), $("$ENV/bin/bowtie2" --version 2>&1 | awk 'NR == 1 { print $NF }'), samtools $("$ENV/bin/samtools" --version | awk 'NR == 1 { print $2 }'), $("$ENV/bin/bedtools" --version)"

# ---- Data: FASTQ from ENA, checked against their md5 ----
mkdir -p "$DATA/fastq" "$DATA/reference"
samplesheet="$DATA/samplesheet.csv"
echo "sample,fastq,subunit,genotype" > "$samplesheet"
tail -n +2 "$REPO/assets/runs.tsv" | while IFS=$'\t' read -r run sample subunit genotype url md5; do
    fq="$DATA/fastq/$run.fastq.gz"
    if [ ! -s "$fq" ] || [ "$(md5sum "$fq" | cut -d' ' -f1)" != "$md5" ]; then
        echo "downloading $run ($sample)"
        curl -fsSL --retry 3 -o "$fq" "$url"
        if [ "$(md5sum "$fq" | cut -d' ' -f1)" != "$md5" ]; then
            echo "STOP: md5 of $fq does not match ENA" >&2
            exit 1
        fi
    fi
    echo "$sample,$fq,$subunit,$genotype" >> "$samplesheet"
done

# ---- Reference: E. coli K-12 MG1655, RefSeq ----
fasta="$DATA/reference/$REFERENCE.fna"
gff="$DATA/reference/$REFERENCE.gff"
if [ ! -s "$fasta" ] || [ ! -s "$gff" ]; then
    echo "downloading the reference $REFERENCE"
    (
        cd "$DATA/reference"
        curl -fsSL --retry 3 -O "$REFERENCE_URL/md5checksums.txt"
        for ext in genomic.fna.gz genomic.gff.gz; do
            curl -fsSL --retry 3 -O "$REFERENCE_URL/${REFERENCE}_$ext"
            grep "${REFERENCE}_$ext\$" md5checksums.txt | sed 's#\./##' | md5sum -c -
        done
        gunzip -c "${REFERENCE}_genomic.fna.gz" > "$REFERENCE.fna"
        gunzip -c "${REFERENCE}_genomic.gff.gz" > "$REFERENCE.gff"
    )
fi

# ---- Transcription start sites (step 15): RegulonDB PromoterSet.gff3 ----
# Same coordinates as the reference (NC_000913.3). RegulonDB publishes no
# checksum and updates the file between releases: it is downloaded once and
# kept, with the date and its md5 in tss_source.txt, so that later runs use
# the same file. Delete both to update it.
tss_gff="$DATA/reference/RegulonDB_PromoterSet.gff3"
if [ ! -s "$tss_gff" ]; then
    echo "downloading the TSS from RegulonDB"
    curl -fsSL --retry 3 -o "$tss_gff" "$TSS_URL"
    if ! grep -q 'transcription_start_site' "$tss_gff"; then
        echo "STOP: $TSS_URL did not return a GFF3 of TSS" >&2
        exit 1
    fi
    {
        echo "source     : $TSS_URL"
        echo "downloaded : $(date '+%F %T')"
        echo "md5        : $(md5sum "$tss_gff" | cut -d' ' -f1)"
        echo "TSS        : $(grep -c 'transcription_start_site' "$tss_gff")"
    } > "$DATA/reference/tss_source.txt"
fi
cat "$DATA/reference/tss_source.txt"

# ---- Genomes of the step 19 panel (assets/conservation_panel.tsv), NCBI Datasets ----
# Downloaded once (136 MB) and kept, with the date and md5 of every file in
# data/conservation/source.tsv. Step 19 runs only if every genome is there and
# the DIAMOND environment exists (sbatch slurm/create_env.sh diamond diamond=2.1.11).
conservation_dir="$DATA/conservation"
conservation_opt=()
if [ ! -x "$HOME/envs/diamond/bin/diamond" ]; then
    echo "WARNING: no DIAMOND environment in $HOME/envs/diamond: step 19 skipped" >&2
elif bash "$REPO/slurm/fetch_conservation.sh" "$REPO/assets/conservation_panel.tsv" "$conservation_dir"; then
    conservation_opt=(--conservation_dir "$conservation_dir")
else
    echo "WARNING: some genomes of the step 19 panel could not be downloaded: step 19 skipped" >&2
fi

# ---- Read inspection: adapter, read lengths and random bases at the ends ----
# 50,000 reads per library. pipefail is off here: awk stops reading early.
inspection="$DATA/read_inspection.txt"
if [ ! -s "$inspection" ]; then
    set +o pipefail
    {
        echo "Read inspection, first 50,000 reads of each library ($(date '+%F'))"
        echo "Known adapters, % of reads that contain the first 12 nt:"
        echo "  TruSeq/NEBNext AGATCGGAAGAG | small RNA TGGAATTCTCGG | Ingolia linker CTGTAGGCACCA | Nextera CTGTCTCTTATA | polyA AAAAAAAAAAAA"
        for fq in "$DATA"/fastq/*.fastq.gz; do
            echo
            echo "== $(basename "$fq")"
            zcat "$fq" | awk 'NR % 4 == 2 { print } NR >= 200000 { exit }' > "$DATA/.sample_reads.txt"
            awk '{ n[length($0)]++ } END { printf "read lengths:"; for (l in n) printf " %s:%d", l, n[l]; print "" }' "$DATA/.sample_reads.txt"
            for a in AGATCGGAAGAG TGGAATTCTCGG CTGTAGGCACCA CTGTCTCTTATA AAAAAAAAAAAA; do
                awk -v a="$a" 'index($0, a) { h++ } END { printf "  %s %.1f%%\n", a, 100 * h / NR }' "$DATA/.sample_reads.txt"
            done
            echo "most frequent 12-mers starting at position 20-50 (adapter or linker candidates):"
            awk '{ for (i = 21; i <= 51 && i + 11 <= length($0); i += 3) k[substr($0, i, 12)]++ }
                 END { for (s in k) print k[s], s }' "$DATA/.sample_reads.txt" | sort -k1,1nr | awk 'NR <= 8 { print "  " $0 }'
            echo "base composition of the first 8 positions (random bases or UMIs look flat):"
            awk '{ for (i = 1; i <= 8; i++) c[i, substr($0, i, 1)]++ }
                 END { for (i = 1; i <= 8; i++) printf "  pos %d  A %.2f C %.2f G %.2f T %.2f\n", i, c[i,"A"]/NR, c[i,"C"]/NR, c[i,"G"]/NR, c[i,"T"]/NR }' "$DATA/.sample_reads.txt"
        done
        rm -f "$DATA/.sample_reads.txt"
    } > "$inspection"
    set -o pipefail
fi
echo "read inspection: $inspection"

# ---- Parameters of the run ----
if [ ! -s "$BASE/run_params.yaml" ]; then
    cat > "$BASE/run_params.yaml" <<'YAML'
# Parameters of the run, passed to Nextflow with -params-file.
# Fill in the adapter after reading data/read_inspection.txt.
# NAR 2019 methods (TruSeq Small RNA kit): TGGAATTCTCGGGTGCCAAGGAACTC
adapter: null
trim_5p: 0
min_length: 12
remove_biotypes: rRNA,tRNA,ncRNA,tmRNA,SRP_RNA,RNase_P_RNA
min_mapq: 10
YAML
fi
if grep -qE '^adapter: *(null)?$' "$BASE/run_params.yaml"; then
    echo "STOP: no adapter in $BASE/run_params.yaml. Read $inspection, fill it in and launch again."
    cat "$inspection"
    exit 0
fi

# ---- Pipeline ----
mkdir -p "$BASE/results/pipeline_info"
nextflow run "$REPO" \
    -profile pyrene \
    -resume \
    -work-dir "$BASE/work" \
    -params-file "$BASE/run_params.yaml" \
    -with-report "$BASE/results/pipeline_info/execution_report_${SLURM_JOB_ID:-local}.html" \
    -with-trace "$BASE/results/pipeline_info/execution_trace_${SLURM_JOB_ID:-local}.txt" \
    --input "$samplesheet" \
    --genome_fasta "$fasta" \
    --genome_gff "$gff" \
    --tss_gff "$tss_gff" \
    "${conservation_opt[@]}" \
    --outdir "$BASE/results"

# ---- Short report, to download with FileZilla ----
sorted_table() { head -n 1 "$1"; tail -n +2 "$1" | sort -k1,1 -k2,2; }
report="$BASE/results/run_all_report.txt"
{
    echo "30s-footprint-pipeline, job ${SLURM_JOB_ID:-local}, $(date '+%F %T')"
    echo "repository: $(cd "$REPO" && git rev-parse --short HEAD)"
    echo
    echo "== Reads kept at each step (reports/read_summary.tsv)"
    sorted_table "$BASE/results/reports/read_summary.tsv"
    echo
    echo "== Footprint lengths"
    cat "$BASE/results/04_footprint_qc/footprint_lengths_report.txt"
    echo
    echo "== Reads around start codons (reports/start_windows_summary.tsv)"
    sorted_table "$BASE/results/reports/start_windows_summary.tsv"
    echo
    echo "== Upstream 30S binding sites (reports/urbs_summary.tsv; TSS $(grep '^downloaded' "$DATA/reference/tss_source.txt"))"
    sorted_table "$BASE/results/reports/urbs_summary.tsv"
    echo
    if [ -f "$BASE/results/08_urbs/genotypes/rarefaction.tsv" ]; then
        echo "== Reference at the depth of each genotype (08_urbs/genotypes/rarefaction.tsv)"
        cat "$BASE/results/08_urbs/genotypes/rarefaction.tsv"
        echo
        echo "== Reference uRBS_fdr sites in each genotype (reports/genotype_comparison.tsv)"
        cat "$BASE/results/reports/genotype_comparison.tsv"
        echo
    fi
    if [ -f "$BASE/results/09_usd/usd_summary.tsv" ]; then
        echo "== Pairing with the anti-SD against matched background (09_usd/usd_summary.tsv)"
        echo "   dG: kcal/mol, medians; P: P(lower than background); excess: dG minus its shuffled copies"
        printf 'genotype\tregion\tclass\tn\tdG\tdG_bg\tP_dG\tp\texcess\texcess_bg\tP_excess\tp_excess\n'
        awk -F'\t' 'NR > 1 { k = $1 "\t" $2 "\t" $3; if (!(k in seen)) { seen[k] = 1; order[++n] = k }; v[k, $4] = $5 }
            END {
                for (i = 1; i <= n; i++) { k = order[i]
                    print k, v[k, "n"], v[k, "median_dG"], v[k, "median_dG_background"], v[k, "P_lower_dG"],
                          v[k, "mann_whitney_p_dG"], v[k, "median_dG_excess"], v[k, "median_dG_excess_background"],
                          v[k, "P_lower_dG_excess"], v[k, "mann_whitney_p_dG_excess"] }
            }' OFS='\t' "$BASE/results/09_usd/usd_summary.tsv" | sort -t$'\t' -k1,1 -k2,2 -k3,3
        echo
    fi
    if [ -f "$BASE/results/10_access/access_summary.tsv" ]; then
        echo "== Accessibility against matched background (10_access/access_summary.tsv)"
        echo "   acc: mean P(unpaired) per base; open_gc: opening energy minus its G+C and length fit;"
        echo "   total: anti-SD duplex + energy to open the paired bases (kcal/mol); medians; P: P(lower than background)"
        printf 'genotype\tregion\tclass\tn\tacc\tacc_bg\tP_acc\tp\topen_gc\topen_gc_bg\tP_open_gc\tp\ttotal\ttotal_bg\tP_total\tp\n'
        awk -F'\t' 'NR > 1 && $1 != "all" { k = $1 "\t" $2 "\t" $3; if (!(k in seen)) { seen[k] = 1; order[++n] = k }; v[k, $4] = $5 }
            END {
                for (i = 1; i <= n; i++) { k = order[i]
                    if (k ~ /\tbackground$/) continue
                    print k, v[k, "n_acc"], v[k, "median_acc"], v[k, "median_acc_background"], v[k, "P_lower_acc"],
                          v[k, "mann_whitney_p_acc"], v[k, "median_dG_open_gc"], v[k, "median_dG_open_gc_background"],
                          v[k, "P_lower_dG_open_gc"], v[k, "mann_whitney_p_dG_open_gc"], v[k, "median_dG_total"],
                          v[k, "median_dG_total_background"], v[k, "P_lower_dG_total"], v[k, "mann_whitney_p_dG_total"] }
            }' OFS='\t' "$BASE/results/10_access/access_summary.tsv" | sort -t$'\t' -k1,1 -k2,2 -k3,3
        echo
    fi
    if [ -f "$BASE/results/10_access/start_summary.tsv" ]; then
        echo "== Start region (-20..+14) of the tested genes, and sites against the start of their own mRNA (10_access/start_summary.tsv)"
        echo "   between_genes: group against reference (no_site or site); acc: P(unpaired), higher = more open;"
        echo "   dG_open_gc: opening energy minus its G+C fit, lower = more open. within_mRNA_FarUTR: delta = site - start of its gene"
        printf 'genotype\ttest\tgroup\treference\tmetric\tn\tn_ref\tmedian\tmedian_ref\tp\n'
        awk -F'\t' 'NR > 1 && $2 != "fit" {
                k = $1 "\t" $2 "\t" $3 "\t" $4; if (!(k in seen)) { seen[k] = 1; order[++n] = k }; v[k, $5] = $6
                if ($5 ~ /^n_/ && $5 !~ /_reference$/) { m = substr($5, 3); if (!((k, m) in hasm)) { hasm[k, m] = 1; ms[k] = ms[k] " " m } }
            }
            END {
                for (i = 1; i <= n; i++) { k = order[i]; c = split(ms[k], mm, " ")
                    for (j = 1; j <= c; j++) { m = mm[j]
                        if (k ~ /\tzero$/)
                            print k, m, v[k, "n_" m], "-", v[k, "median_" m], 0, v[k, "signed_rank_p_" m]
                        else
                            print k, m, v[k, "n_" m], v[k, "n_" m "_reference"], v[k, "median_" m], v[k, "median_" m "_reference"], v[k, "mann_whitney_p_" m] } }
            }' OFS='\t' "$BASE/results/10_access/start_summary.tsv" | sort -t$'\t' -k1,1 -k2,2 -k3,3 -k4,4
        echo
    fi
    if [ -f "$BASE/results/11_motifs/motif_summary.tsv" ]; then
        echo "== De novo motifs, STREME (11_motifs/motif_summary.tsv; sets in motif_sets.tsv)"
        echo "   controls: background (same length and region), background_gc (also G+C), shuffled (dinucleotides)"
        echo "   significant motifs (E <= params.motif_evalue); sd_like: AGGA/GGAG/GAGG; au_rich: mean A+U >= 0.65"
        awk -F'\t' 'NR == 1 || $9 == "yes" { print $1, $2, $3, $5, $7, $8, $10, $12 }' OFS='\t' \
            "$BASE/results/11_motifs/motif_summary.tsv"
        echo
    fi
    if [ -f "$BASE/results/reports/seed_summary.tsv" ]; then
        echo "== Steps 16-18 over the seeds (reports/seed_summary.tsv): p-values significant in at least one seed"
        echo "   seed_1 is the value in 09_usd/, 10_access/ and 11_motifs/; the last column counts the seeds with p <= 0.05"
        awk -F'	' 'NR == 1 || ($9 != "NA" && $4 > 0 && $7 <= 0.05)' OFS='	' "$BASE/results/reports/seed_summary.tsv"             | cut -f1-9
        echo
        echo "== Motifs over the seeds (reports/motif_seed_summary.tsv): sets and controls with a significant motif in some seed"
        awk -F'	' 'NR == 1 || $5 > 0' "$BASE/results/reports/motif_seed_summary.tsv"
        echo
    fi
    if [ -f "$BASE/results/12_conservation/conservation_summary.tsv" ]; then
        echo "== Conservation of SD-like motif positions in the orthologs (12_conservation/)"
        echo "   orthologs per genome (ortholog_metrics.tsv):"
        awk -F'\t' '$2 == "orthologs" { printf "   %s %s", $1, $3; if (++n % 4 == 0) print "" } END { print "" }' \
            "$BASE/results/12_conservation/ortholog_metrics.tsv"
        echo "   pooled over the gradient: motifs, motif-genome pairs with an ortholog, conserved, expected, obs/exp"
        printf 'genotype\tthreshold\tgroup\tmotifs\twith_ortholog\tconserved\texpected\tobs_exp\n'
        awk -F'\t' 'NR > 1 && $4 == "gradient" && $3 !~ /\|/ { k = $1 "\t" $2 "\t" $3; if (!(k in seen)) { seen[k] = 1; order[++n] = k }; v[k, $5] = $6 }
            END { for (i = 1; i <= n; i++) { k = order[i]
                      print k, v[k, "motifs"], v[k, "with_ortholog"], v[k, "conserved"], v[k, "expected"], v[k, "obs_exp"] } }' \
            OFS='\t' "$BASE/results/12_conservation/conservation_summary.tsv" | sort -t$'\t' -k1,1 -k2,2 -k3,3
        echo "   excess per motif, Mann-Whitney (group against reference):"
        printf 'genotype\tthreshold\tcomparison\tn\tn_ref\tmedian\tmedian_ref\tp\n'
        awk -F'\t' 'NR > 1 && $3 ~ /\|/ { k = $1 "\t" $2 "\t" $3; if (!(k in seen)) { seen[k] = 1; order[++n] = k }; v[k, $5] = $6 }
            END { for (i = 1; i <= n; i++) { k = order[i]
                      print k, v[k, "n_excess"], v[k, "n_excess_reference"], v[k, "median_excess"],
                            v[k, "median_excess_reference"], v[k, "mann_whitney_p_excess"] } }' \
            OFS='\t' "$BASE/results/12_conservation/conservation_summary.tsv" | sort -t$'\t' -k1,1 -k2,2 -k3,3
        echo
    fi
    if [ -f "$BASE/results/13_candidates/candidates.tsv" ]; then
        echo "== Ranked candidates (13_candidates/candidates.tsv): the first 10 per genotype and region"
        echo "   uRBS_fdr first, then score = mean percentile of strength, uSD (dG_excess), access (dG_total), conservation"
        awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i }
            NR == 1 || $c["rank"] <= 10 {
                print $c["genotype"], $c["region"], $c["rank"], $c["gene"], $c["site_start"], $c["uRBS_fdr"],
                      $c["ratio_30S_70S"], $c["sd_motif"], $c["dG_excess"], $c["dG_total"], $c["usd_excess"], $c["score"] }' \
            OFS='\t' "$BASE/results/13_candidates/candidates.tsv"
        echo
    fi
    echo "== Disk"
    du -sh "$BASE/results" "$BASE/work"
} > "$report"
cat "$report"
