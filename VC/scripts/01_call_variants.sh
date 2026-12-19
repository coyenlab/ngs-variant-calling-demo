#!/bin/bash
# Run with: conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/01_call_variants.sh [BASE_DIR] [DOWNLOAD:true|false]
# (env spec: VC/envs/environment.yml)

# -----------------------------------
# Setup: Define Directories & Files
# -----------------------------------

# base_dir can be passed as $1; defaults to the project root (two levels above this script).
# (Derived from the script location, so it keeps working if the project folder is renamed or moved.)
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base_dir="${1:-$(dirname "$(dirname "${script_dir}")")}"

# Allow download_files to be passed as an argument or default to true
download_files="${2:-true}"

ref_dir="${base_dir}/supporting_files/hg38"
ref="${ref_dir}/hg38.fa"
known_sites="${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf"
aligned_reads="${base_dir}/VC/aligned_reads"
reads="${base_dir}/VC/reads"

# Read-group fields: SM is the biological sample (1000 Genomes ID); ID/LB identify the run.
# (Earlier runs used SM:SRR062634; the existing BAM/VCF headers were renamed to HG00096.)
sample_id="HG00096"
run_id="SRR062634"
results="${base_dir}/VC/results"
data="${base_dir}/VC/data"
log_dir="${base_dir}/VC/logs"
checkpoint_dir="${base_dir}/VC/checkpoints"

# Create necessary directories
mkdir -p "$log_dir" "$checkpoint_dir"

# Log file
log_file="${log_dir}/pipeline.log"

# Logging function
log() {
    local message
    message="$(date '+%Y-%m-%d %H:%M:%S') - $1"
    echo "$message" | tee -a "$log_file"
}

# Error handling function
check_status() {
    if [ $? -ne 0 ]; then
        log "ERROR: $1"
        exit 1
    fi
}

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

# -----------------------------------
# Step 1: Create Required Directories
# -----------------------------------

if ! is_step_done "create_dirs"; then
    log "Creating required directories..."
    mkdir -p "$ref_dir" "$aligned_reads" "$reads" "$results" "$data"
    check_status "Failed to create directories"
    mark_step_done "create_dirs"
    log "Directories created successfully."
else
    log "Skipping directory creation (already completed)."
fi

# -----------------------------------
# Step 2: Download Required Files
# -----------------------------------

if [[ "$download_files" == "true" ]] && ! is_step_done "download_files"; then
    log "Downloading required files..."

    # Check if files exist before downloading
    if [[ ! -f "${reads}/SRR062634_1.filt.fastq.gz" ]]; then
        wget -P "$reads" ftp://ftp-trace.ncbi.nih.gov/1000genomes/ftp/phase3/data/HG00096/sequence_read/SRR062634_1.filt.fastq.gz
        check_status "Failed to download SRR062634_1.filt.fastq.gz"
    else
        log "${reads}/SRR062634_1.filt.fastq.gz already exists, skipping download."
    fi

    if [[ ! -f "${reads}/SRR062634_2.filt.fastq.gz" ]]; then
        wget -P "$reads" ftp://ftp-trace.ncbi.nih.gov/1000genomes/ftp/phase3/data/HG00096/sequence_read/SRR062634_2.filt.fastq.gz
        check_status "Failed to download SRR062634_2.filt.fastq.gz"
    else
        log "${reads}/SRR062634_2.filt.fastq.gz already exists, skipping download."
    fi

    if [[ ! -f "${ref_dir}/hg38.fa.gz" ]]; then
        wget -P "$ref_dir" https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
        check_status "Failed to download reference genome"
    else
        log "${ref_dir}/hg38.fa.gz already exists, skipping download."
    fi

    if [[ ! -f "${ref_dir}/hg38.fa" ]]; then
        if [[ -f "${ref_dir}/hg38.fa.gz" ]]; then
            gunzip "$ref_dir/hg38.fa.gz"
            check_status "Failed to unzip reference genome"
        else
            log "${ref_dir}/hg38.fa.gz does not exist, can not unzip."
        fi
    else
        log "${ref_dir}/hg38.fa already exists, skipping unzip."
    fi

    if [[ ! -f "${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf" ]]; then
        wget -P "$ref_dir" https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf
        check_status "Failed to download known sites file"
    else
        log "${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf already exists, skipping download."
    fi

    if [[ ! -f "${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf.idx" ]]; then
        wget -P "$ref_dir" https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.idx
        check_status "Failed to download known sites index file"
    else
        log "${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf.idx already exists, skipping download."
    fi
    mark_step_done "download_files"
    log "All required files downloaded successfully."
else
    log "Skipping file download (already completed or disabled)."
fi

# -----------------------------------
# Step 2b: Prepare reference indexes
# Runs regardless of download setting, and only builds what is missing.
# -----------------------------------

if [[ ! -f "${ref}" ]]; then
    log "ERROR: reference ${ref} not found."
    exit 1
fi

if [[ ! -f "${ref}.fai" ]]; then
    log "Creating .fai index..."
    samtools faidx "${ref}"
    check_status "Failed to create .fai index"
else
    log "${ref}.fai already exists, skipping."
fi

if [[ ! -f "${ref%.fa}.dict" ]]; then
    log "Creating sequence dictionary..."
    gatk CreateSequenceDictionary -R "${ref}" -O "${ref%.fa}.dict"
    check_status "Failed to create sequence dictionary"
else
    log "${ref%.fa}.dict already exists, skipping."
fi

if [[ ! -f "${ref}.bwt" ]]; then
    log "Indexing reference genome with BWA (this takes ~1 hour)..."
    bwa index "${ref}"
    check_status "Failed to index reference genome with BWA"
else
    log "BWA index for ${ref} already exists, skipping."
fi

# -----------------------------------
# Step 3: Quality Control (FastQC)
# -----------------------------------

if ! is_step_done "fastqc"; then
  log "Running FastQC..."

  fastqc "${reads}/SRR062634_1.filt.fastq.gz" -o "${reads}/"
  check_status "FastQC failed for SRR062634_1.filt.fastq.gz"

  fastqc "${reads}/SRR062634_2.filt.fastq.gz" -o "${reads}/"
  check_status "FastQC failed for SRR062634_2.filt.fastq.gz"

  mark_step_done "fastqc"
  log "FastQC completed successfully."
else
  log "Skipping FastQC (already completed)."
fi

# -----------------------------------
# Step 4: Mapping with BWA-MEM
# -----------------------------------

if ! is_step_done "bwa_mapping"; then
  log "Aligning reads with BWA-MEM..."
  bwa mem -t 4 -R "@RG\tID:${run_id}\tLB:${run_id}\tPL:ILLUMINA\tSM:${sample_id}" "${ref}" \
    "${reads}/SRR062634_1.filt.fastq.gz" "${reads}/SRR062634_2.filt.fastq.gz" > "${aligned_reads}/SRR062634.paired.sam"
  check_status "BWA-MEM alignment failed"

  mark_step_done "bwa_mapping"
  log "BWA-MEM mapping completed successfully."
else
  log "Skipping BWA-MEM mapping (already completed)."
fi

# -----------------------------------
# Step 5: Mark Duplicates and Sort
# -----------------------------------

if ! is_step_done "mark_duplicates"; then
  log "Running MarkDuplicatesSpark..."
  gatk MarkDuplicatesSpark -I "${aligned_reads}/SRR062634.paired.sam" -O "${aligned_reads}/SRR062634_sorted_dedup_reads.bam"
  check_status "MarkDuplicatesSpark failed"

  mark_step_done "mark_duplicates"
  log "Duplicates marked and sorted."
else
  log "Skipping MarkDuplicatesSpark (already completed)."
fi

#### starting Updated file here
# -----------------------------------
# Step 6: Base Quality Score Recalibration (BQSR)
# -----------------------------------

if ! is_step_done "bqsr"; then
  log "Building BQSR model..."
  gatk BaseRecalibrator -I "${aligned_reads}/SRR062634_sorted_dedup_reads.bam" -R "${ref}" --known-sites "$known_sites" -O "${data}/recal_data.table"
  check_status "BaseRecalibrator failed"

  log "Applying BQSR model..."
  gatk ApplyBQSR -I "${aligned_reads}/SRR062634_sorted_dedup_reads.bam" -R "${ref}" --bqsr-recal-file "${data}/recal_data.table" -O "${aligned_reads}/SRR062634_sorted_dedup_bqsr_reads.bam"
  check_status "ApplyBQSR failed"

  mark_step_done "bqsr"
  log "BQSR applied successfully."
else
  log "Skipping BQSR (already completed)."
fi


# -----------------------------------
# Step 7: Collecting alignment and insert size metrics
# -----------------------------------

if ! is_step_done "AlignmentSizes_collection"; then
  log "Collecting Alignment Summary Metrics..."
  gatk CollectAlignmentSummaryMetrics R="${ref}" I="$aligned_reads/SRR062634_sorted_dedup_bqsr_reads.bam" O="$aligned_reads/alignment_metrics.txt"
  check_status "CollectAlignmentSummaryMetrics failed"
  
  log "Collecting Collect Insert Size Metrics..."
  gatk CollectInsertSizeMetrics INPUT="$aligned_reads/SRR062634_sorted_dedup_bqsr_reads.bam" OUTPUT="$aligned_reads/insert_size_metrics.txt" HISTOGRAM_FILE="$aligned_reads/insert_size_histogram.pdf"
  check_status "CollectInsertSizeMetrics failed"

  mark_step_done "AlignmentSizes_collection"
  log "Collecting alignment and insert size metrics applied successfully."
else
  log "Collecting alignment and insert size metrics (already completed)."
fi


# -----------------------------------
# Step 8: Variant calling using GATK HaplotypeCaller
# -----------------------------------

if ! is_step_done "variant_calling"; then
  log "Calling variants with GATK HaplotypeCaller..."
  gatk HaplotypeCaller -R "${ref}" -I "${aligned_reads}/SRR062634_sorted_dedup_bqsr_reads.bam" -O "${results}/raw_variants.vcf"
  check_status "HaplotypeCaller failed"
  
  log "Calling SNPs with GATK SelectVariants..."
  gatk SelectVariants -R "${ref}" -V "$results/raw_variants.vcf" --select-type SNP -O "$results/raw_snps.vcf"
  check_status "SelectVariants snps failed"
  
  log "Calling INDEL with GATK SelectVariants..."
  gatk SelectVariants -R "${ref}" -V "$results/raw_variants.vcf" --select-type INDEL -O "$results/raw_indels.vcf"
  check_status "SelectVariants indels failed"
  
  mark_step_done "variant_calling"
  log "Variant calling completed successfully."
else
  log "Skipping Variant Calling (already completed)."
fi

# -----------------------------------
# Final Message
# -----------------------------------

log "Pipeline execution completed successfully."

  

