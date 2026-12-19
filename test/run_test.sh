#!/bin/bash
# End-to-end smoke test on a 2 Mb slice of chr20 (≈16 k read pairs). Runs in a few minutes.
#
# Usage (with the ngs-tools-v2 env active, or via conda run):
#   conda run --no-capture-output -n ngs-tools-v2 bash test/run_test.sh [WORK_DIR]
#
# Test data (test/data/), derived from the full HG00096 / SRR062634 run:
#   - hg38 chr20:10,000,001-12,000,000, renamed to "chr20" with coordinates starting at 1
#   - read pairs that aligned to that region (pre-BQSR, duplicates kept)
#   - dbSNP 138 records in the region, positions shifted to match, INFO removed
#   - expected_raw_variants.tsv: HaplotypeCaller calls from the full-genome run in the region
#
# Runs 01_call_variants.sh (no downloads) and 02_filter_annotate.sh with SKIP_ANNOTATION=true
# (Funcotator data is ~3 GB, too large for CI), then checks the outputs.

set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
data="${repo}/test/data"
work="${1:-$(mktemp -d -t vc-test-XXXXXX)}"
min_recall="${MIN_RECALL:-0.90}"   # share of full-run calls in the region the test must recover

echo "== Test workspace: ${work}"
mkdir -p "${work}/VC/reads" "${work}/supporting_files/hg38"

# Lay out inputs under the names the pipeline expects
cp "${data}/SRR062634_chr20_10-12Mb_1.fastq.gz" "${work}/VC/reads/SRR062634_1.filt.fastq.gz"
cp "${data}/SRR062634_chr20_10-12Mb_2.fastq.gz" "${work}/VC/reads/SRR062634_2.filt.fastq.gz"
gunzip -c "${data}/hg38_chr20_10-12Mb.fa.gz" > "${work}/supporting_files/hg38/hg38.fa"
gunzip -c "${data}/dbsnp138_chr20_10-12Mb.vcf.gz" > "${work}/supporting_files/hg38/Homo_sapiens_assembly38.dbsnp138.vcf"
gatk IndexFeatureFile -I "${work}/supporting_files/hg38/Homo_sapiens_assembly38.dbsnp138.vcf" > "${work}/index_dbsnp.log" 2>&1

echo "== Step 1: alignment and variant calling"
bash "${repo}/VC/scripts/01_call_variants.sh" "${work}" false > "${work}/step1.out" 2>&1 \
    || { tail -30 "${work}/step1.out"; echo "FAIL: 01_call_variants.sh"; exit 1; }

echo "== Step 2: filtering (annotation skipped)"
SKIP_ANNOTATION=true bash "${repo}/VC/scripts/02_filter_annotate.sh" "${work}" > "${work}/step2.out" 2>&1 \
    || { tail -30 "${work}/step2.out"; echo "FAIL: 02_filter_annotate.sh"; exit 1; }

# ---------------- Checks ----------------
results="${work}/VC/results"
fail=0
count() { grep -vc '^#' "$1" || true; }
check() { if eval "$2"; then echo "  PASS  $1"; else echo "  FAIL  $1"; fail=1; fi; }

raw=$(count "${results}/raw_variants.vcf")
snps=$(count "${results}/raw_snps.vcf")
indels=$(count "${results}/raw_indels.vcf")
final_snps=$(count "${results}/analysis-ready-snps-filteredGT.vcf")
final_indels=$(count "${results}/analysis-ready-indels-filteredGT.vcf")

# Recall against the full-genome run: same CHROM/POS/REF/ALT
expected=$(( $(wc -l < "${data}/expected_raw_variants.tsv") - 1 ))
recovered=$(awk -F'\t' 'NR==FNR { if (FNR>1) e[$1":"$2":"$3":"$4]=1; next }
                        !/^#/ && (($1":"$2":"$4":"$5) in e) { n++ } END { print n+0 }' \
            "${data}/expected_raw_variants.tsv" "${results}/raw_variants.vcf")
recall=$(awk -v r="${recovered}" -v e="${expected}" 'BEGIN { printf "%.3f", (e ? r/e : 0) }')

echo "== Results"
echo "  raw variants: ${raw} (SNPs ${snps}, indels ${indels})"
echo "  final (PASS site + PASS genotype): SNPs ${final_snps}, indels ${final_indels}"
echo "  recall vs full-genome run: ${recovered}/${expected} = ${recall} (threshold ${min_recall})"
echo "== Checks"
check "BAM after BQSR exists"                 "[[ -s '${work}/VC/aligned_reads/SRR062634_sorted_dedup_bqsr_reads.bam' ]]"
check "alignment metrics written"             "[[ -s '${work}/VC/aligned_reads/alignment_metrics.txt' ]]"
check "insert-size histogram written"         "[[ -s '${work}/VC/aligned_reads/insert_size_histogram.pdf' ]]"
check "raw calls split into SNPs + indels"    "(( snps > 0 && indels > 0 && snps + indels == raw ))"
check "final SNP and indel sets non-empty"    "(( final_snps > 0 && final_indels > 0 ))"
check "filters only remove variants"          "(( final_snps <= snps && final_indels <= indels ))"
check "recall >= ${min_recall}"               "awk -v r='${recall}' -v m='${min_recall}' 'BEGIN { exit !(r >= m) }'"
check "all step-1 checkpoints written"        "[[ \$(ls '${work}/VC/checkpoints'/*.done | wc -l) -ge 10 ]]"

if (( fail )); then echo "== TEST FAILED (workspace kept: ${work})"; exit 1; fi
echo "== ALL CHECKS PASSED"
