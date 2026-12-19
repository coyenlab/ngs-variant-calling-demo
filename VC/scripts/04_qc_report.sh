#!/bin/bash
# Build a single MultiQC report from the pipeline's QC outputs.
#
# Usage: conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/04_qc_report.sh [BASE_DIR]
#
# Collects   FastQC (VC/reads/*_fastqc.zip), BQSR table (VC/data/recal_data.table),
#            Picard alignment + insert-size metrics (VC/aligned_reads/*_metrics.txt),
#            samtools flagstat and bcftools stats (generated here, in VC/qc/)
# Writes     VC/qc/multiqc_report.html

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base_dir="${1:-$(dirname "$(dirname "${script_dir}")")}"
vc="${base_dir}/VC"
qc="${vc}/qc"
bam="${vc}/aligned_reads/SRR062634_sorted_dedup_bqsr_reads.bam"
mkdir -p "${qc}"

log() { echo "$(date '+%Y-%m-%d %H:%M:%S') - $1"; }

if [[ -f "${bam}" ]]; then
    log "samtools flagstat..."
    samtools flagstat -@ 4 "${bam}" > "${qc}/HG00096.flagstat.txt"
else
    log "BAM not found, skipping flagstat: ${bam}"
fi

for t in snps indels; do
    vcf="${vc}/results/analysis-ready-${t}-filteredGT.vcf"
    if [[ -f "${vcf}" ]]; then
        log "bcftools stats (${t})..."
        bcftools stats "${vcf}" > "${qc}/HG00096_final_${t}.bcftools_stats.txt"
    else
        log "VCF not found, skipping: ${vcf}"
    fi
done

# Readable sample labels in the report (file-derived name -> label)
printf '%s\t%s\n' \
    "SRR062634_1.filt"                   "HG00096 R1" \
    "SRR062634_2.filt"                   "HG00096 R2" \
    "SRR062634_sorted_dedup_bqsr_reads"  "HG00096" \
    "analysis-ready-snps-filteredGT"     "HG00096 final SNPs" \
    "analysis-ready-indels-filteredGT"   "HG00096 final indels" \
    > "${qc}/sample_names.tsv"

log "MultiQC..."
# Run from VC/ with relative paths so no absolute (user-specific) paths end up in the report
cd "${vc}"
multiqc --force --quiet \
    --title "ngs-variant-calling-demo: HG00096 (SRR062634)" \
    --comment "Low-coverage 1000 Genomes WGS, GATK4 Best Practices on hg38. Variant stats are for the final filtered sets." \
    --replace-names qc/sample_names.tsv \
    --cl-config "show_analysis_paths: False" \
    --filename multiqc_report.html \
    --outdir qc \
    reads data aligned_reads qc

log "Report: ${qc}/multiqc_report.html"
