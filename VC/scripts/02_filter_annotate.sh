#!/bin/bash

# Run with: conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/02_filter_annotate.sh [BASE_DIR]
# (env spec: VC/envs/environment.yml; the old ngs-tools env has a broken bcftools)

set -e # Exit immediately if a command fails

# Script to filter and annotate variants

# Add funcotator_dataSources.v1.7.20200521g download step
# https://gatk.broadinstitute.org/hc/en-us/articles/360035889931-Funcotator-Information-and-Tutorial#1

# -----------------------------------
# Setup: Define Directories & Files
# -----------------------------------

# base_dir can be passed as $1; defaults to the project root (two levels above this script)
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base_dir="${1:-$(dirname "$(dirname "${script_dir}")")}"
ref_dir="${base_dir}/supporting_files/hg38"
ref="${ref_dir}/hg38.fa"
results="${base_dir}/VC/results"
checkpoint_dir="${base_dir}/VC/checkpoints"
log_dir="${base_dir}/VC/logs"

# Genotype-level filter thresholds.
# SRR062634 is low-coverage 1000 Genomes data (median DP ~3); the old DP < 10
# cutoff removed ~99% of PASS SNPs and kept mainly high-depth artifact regions.
gt_min_dp=3
gt_min_gq=10

# Ensure checkpoint and log directories exist
mkdir -p "${checkpoint_dir}" "${log_dir}"

# Funcotator germline data sources (hg38). Override with the FUNCOTATOR_DATA environment variable.
funcotator_dir="${HOME}/Shared/tools/funcotator_prepackaged_sources/funcotator/hg38"
funcotator_dataSources="${FUNCOTATOR_DATA:-${funcotator_dir}/funcotator_dataSources.v1.8.hg38.20230908g}"

# SKIP_ANNOTATION=true stops after filtering (no Funcotator / tables); used by the test suite
skip_annotation="${SKIP_ANNOTATION:-false}"

# Logging function
log() {
    local message
    message="$(date '+%Y-%m-%d %H:%M:%S') - $1"
    echo "$message" | tee -a "${log_dir}/pipeline.log"
}

# Error handling function
check_status() {
    if [ $? -ne 0 ]; then
        log "ERROR: $1"
        exit 1
    fi
}

# With set -e, a failing command exits before check_status runs; log it here instead
trap 'log "ERROR: command failed at line ${LINENO}: ${BASH_COMMAND}"' ERR

# Function to check if a step has already been completed
is_step_done() {
  local step="$1"
  [[ -f "${checkpoint_dir}/${step}.done" ]]
}

# Function to mark a step as completed
mark_step_done() {
  local step="$1"
  touch "${checkpoint_dir}/${step}.done"
}

# Ensure required files exist
if [[ ! -f "${results}/raw_snps.vcf" ]]; then
    log "ERROR: ${results}/raw_snps.vcf not found."
    exit 1
fi

if [[ ! -f "${results}/raw_indels.vcf" ]]; then
    log "ERROR: ${results}/raw_indels.vcf not found."
    exit 1
fi

# Ensure Funcotator data source exists
if [[ "${skip_annotation}" != "true" && ! -d "${funcotator_dataSources}" ]]; then
    log "ERROR: Funcotator data sources not found at ${funcotator_dataSources}."
    exit 1
fi

# -------------------
# Filter Variants - GATK4
# -------------------

if ! is_step_done "Filter_Variants"; then
    log "Filtering SNPs..."
    gatk VariantFiltration \
        -R "${ref}" \
        -V "${results}/raw_snps.vcf" \
        -O "${results}/filtered_snps.vcf" \
        -filter-name "QD_filter" -filter "QD < 2.0" \
        -filter-name "FS_filter" -filter "FS > 60.0" \
        -filter-name "MQ_filter" -filter "MQ < 40.0" \
        -filter-name "SOR_filter" -filter "SOR > 4.0" \
        -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
        -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0" \
        -genotype-filter-expression "DP < ${gt_min_dp}" \
        -genotype-filter-name "DP_filter" \
        -genotype-filter-expression "GQ < ${gt_min_gq}" \
        -genotype-filter-name "GQ_filter"
    check_status "SNP filtering failed"

    log "Filtering INDELs..."
    gatk VariantFiltration \
        -R "${ref}" \
        -V "${results}/raw_indels.vcf" \
        -O "${results}/filtered_indels.vcf" \
        -filter-name "QD_filter" -filter "QD < 2.0" \
        -filter-name "FS_filter" -filter "FS > 200.0" \
        -filter-name "SOR_filter" -filter "SOR > 10.0" \
        -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -20.0" \
        -genotype-filter-expression "DP < ${gt_min_dp}" \
        -genotype-filter-name "DP_filter" \
        -genotype-filter-expression "GQ < ${gt_min_gq}" \
        -genotype-filter-name "GQ_filter"
    check_status "INDEL filtering failed"

    mark_step_done "Filter_Variants"
    log "Variants filtered successfully."
else
    log "Filtering variants (already completed)."
fi

# -------------------
# Select Variants that PASS filters
# -------------------

if ! is_step_done "Select_PASS_Variants"; then
    log "Selecting PASS variants..."
    gatk SelectVariants --exclude-filtered -V "${results}/filtered_snps.vcf" -O "${results}/analysis-ready-snps.vcf"
    check_status "SNP selection failed"

    gatk SelectVariants --exclude-filtered -V "${results}/filtered_indels.vcf" -O "${results}/analysis-ready-indels.vcf"
    check_status "INDEL selection failed"

    mark_step_done "Select_PASS_Variants"
    log "PASS variants selected."
else
    log "Selecting PASS variants (already completed)."
fi

# -------------------
# Exclude Genotype Filters
# -------------------

if ! is_step_done "Exclude_Genotype_Filters"; then
    log "Excluding genotype filters..."
    # Drop records whose genotype failed DP/GQ: failed genotypes become no-calls, then
    # sites with no called variant genotype are excluded. Replaces the old text grep
    # (fragile; also stripped ##FILTER headers). Uses GATK rather than bcftools because
    # bcftools in the ngs-tools env is broken (missing libgsl.so.25).
    gatk SelectVariants -V "${results}/analysis-ready-snps.vcf" --set-filtered-gt-to-nocall --exclude-non-variants -O "${results}/analysis-ready-snps-filteredGT.vcf"
    check_status "SNP genotype filter removal failed"

    gatk SelectVariants -V "${results}/analysis-ready-indels.vcf" --set-filtered-gt-to-nocall --exclude-non-variants -O "${results}/analysis-ready-indels-filteredGT.vcf"
    check_status "INDEL genotype filter removal failed"

    mark_step_done "Exclude_Genotype_Filters"
    log "Genotype filters excluded."
else
    log "Excluding genotype filters (already completed)."
fi

if [[ "${skip_annotation}" == "true" ]]; then
    log "SKIP_ANNOTATION=true: stopping after filtering (Funcotator and table extraction skipped)."
    exit 0
fi

# -------------------
# Annotate Variants - GATK4 Funcotator
# -------------------

if ! is_step_done "Annotate_Variants"; then
    log "Annotating SNPs with Funcotator..."
    gatk Funcotator \
        --variant "${results}/analysis-ready-snps-filteredGT.vcf" \
        --reference "${ref}" \
        --ref-version hg38 \
        --data-sources-path "${funcotator_dataSources}" \
        --output "${results}/analysis-ready-snps-filteredGT-functotated.vcf" \
        --output-file-format VCF
    check_status "SNP Funcotator annotation failed"

    log "Annotating INDELs with Funcotator..."
    gatk Funcotator \
        --variant "${results}/analysis-ready-indels-filteredGT.vcf" \
        --reference "${ref}" \
        --ref-version hg38 \
        --data-sources-path "${funcotator_dataSources}" \
        --output "${results}/analysis-ready-indels-filteredGT-functotated.vcf" \
        --output-file-format VCF
    check_status "INDEL Funcotator annotation failed"

    mark_step_done "Annotate_Variants"
    log "Variant annotation completed."
else
    log "Annotating variants (already completed)."
fi

# -------------------
# Extract fields from a VCF file to a tab-delimited table
# -------------------

if ! is_step_done "Extract_Fields_To_Table"; then
    log "Extracting fields to tables (SNPs and INDELs)..."
    gatk VariantsToTable \
        -V "${results}/analysis-ready-snps-filteredGT-functotated.vcf" \
        -F CHROM -F POS -F REF -F ALT -F AC -F AN -F DP -F AF -F FUNCOTATION \
        -O "${results}/output_snps.table"
    check_status "VariantsToTable (SNPs) failed"

    gatk VariantsToTable \
        -V "${results}/analysis-ready-indels-filteredGT-functotated.vcf" \
        -F CHROM -F POS -F REF -F ALT -F AC -F AN -F DP -F AF -F FUNCOTATION \
        -O "${results}/output_indels.table"
    check_status "VariantsToTable (INDELs) failed"

    mark_step_done "Extract_Fields_To_Table"
    log "Field extraction completed successfully."
else
    log "Extracting fields to table (already completed)."
fi

log "Script completed successfully."

