# ngs-variant-calling-demo

[![tests](https://github.com/coyenlab/ngs-variant-calling-demo/actions/workflows/test.yml/badge.svg)](https://github.com/coyenlab/ngs-variant-calling-demo/actions/workflows/test.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Germline short-variant calling with GATK4 Best Practices on hg38.** A resumable Bash
pipeline that takes paired-end Illumina reads from the 1000 Genomes Project to filtered,
functionally annotated SNPs and indels. It covers QC, alignment, duplicate marking,
base quality recalibration, variant calling with GATK HaplotypeCaller, hard filtering,
annotation with Funcotator, and extraction of one gene (NBPF1 as the example) into
analysis-ready tables.

> **Data:** sample HG00096 (1000 Genomes, phase 3), run `SRR062634`, about 24 M read
> pairs of 100 bp. This is **low-coverage** data (~1.5× mean, median depth at variant
> sites ≈ 3), and that drives several filtering choices described
> [below](#design-decisions).
>
> **Try it in 3 minutes:** a 2 Mb chr20 test slice is included. See [Testing](#testing).

---

## Pipeline

```mermaid
flowchart LR
    A[FASTQ<br/>SRR062634_1/2] --> B[FastQC]
    A --> C[BWA-MEM<br/>hg38]
    C --> D[MarkDuplicatesSpark]
    D --> E[BaseRecalibrator +<br/>ApplyBQSR<br/>dbSNP 138]
    E --> F[Alignment &<br/>insert-size metrics]
    E --> G[HaplotypeCaller]
    G --> H[SelectVariants<br/>SNPs / INDELs]
    H --> I[VariantFiltration<br/>site + genotype]
    I --> J[Keep PASS sites<br/>and PASS genotypes]
    J --> K[Funcotator<br/>GENCODE 43 etc.]
    K --> L[VariantsToTable]
    L --> M[Gene-level<br/>TSV / CSV]
```

| Stage | Script | Main tools |
|---|---|---|
| 1. Setup, download, QC, alignment, BQSR, calling | `VC/scripts/01_call_variants.sh` | wget, samtools, FastQC, BWA-MEM, GATK4 |
| 2. Filtering, annotation, tables | `VC/scripts/02_filter_annotate.sh` | GATK4 VariantFiltration, SelectVariants, Funcotator, VariantsToTable |
| 3. Gene extraction | `VC/scripts/03_curate_gene.sh` | awk |
| 4. QC report | `VC/scripts/04_qc_report.sh` | samtools flagstat, bcftools stats, MultiQC |

Every step writes a checkpoint (`VC/checkpoints/<step>.done`), so if a run is
interrupted, starting the script again picks up where it stopped. To redo a step,
delete its `.done` file.

---

## Repository layout

```
ngs-variant-calling-demo/
├── README.md
├── LICENSE
├── .gitignore
├── .github/workflows/test.yml       # CI: shellcheck + end-to-end smoke test
├── test/
│   ├── run_test.sh                  # runs steps 1–2 on the chr20 slice and checks the outputs
│   └── data/                        # 3.6 MB: reads, mini reference, dbSNP subset, expected calls
├── VC/
│   ├── envs/
│   │   ├── environment.yml              # portable conda spec (pinned tool versions)
│   │   └── ngs-tools-v2.linux-lock.yml  # full Linux export, for exact reproduction
│   ├── scripts/
│   │   ├── 01_call_variants.sh
│   │   ├── 02_filter_annotate.sh
│   │   ├── 03_curate_gene.sh
│   │   └── 04_qc_report.sh
│   ├── qc/             # MultiQC report (committed); raw stats files (git-ignored)
│   ├── reads/          # FASTQ (git-ignored) + FastQC reports (committed)
│   ├── aligned_reads/  # BAM/SAM (git-ignored) + alignment metrics (committed)
│   ├── data/           # BQSR recalibration table (git-ignored)
│   ├── results/        # VCFs and tables (git-ignored) + curated gene tables (committed)
│   ├── logs/           # pipeline.log (git-ignored)
│   └── checkpoints/    # step markers (git-ignored)
└── supporting_files/hg38/   # reference, BWA index, dbSNP (git-ignored, ~19 GB)
```

Large inputs and outputs (about 47 GB for the full run) are not committed. The pipeline
downloads or regenerates all of them.

---

## Requirements

- Linux or macOS. Tested on Ubuntu under WSL2, 8 cores, 16 GB RAM.
- [Conda](https://github.com/conda-forge/miniforge) (Miniforge recommended).
- Test run: under 1 GB disk, about 3 minutes.
- Full run: about **60 GB free disk space** (reference and index ~19 GB, BAM/SAM ~24 GB,
  reads ~4 GB), plus Funcotator germline data sources for hg38 (about 3 GB). Expect
  about 1 day of compute, most of it HaplotypeCaller.

Pinned tool versions: GATK 4.5.0.0, BWA 0.7.17, samtools/bcftools/htslib 1.21,
Picard 3.3.0, FastQC 0.12.1, R 4.4 (for Picard plots).

> Use only the conda-forge and bioconda channels. Mixing in Anaconda's `defaults` channel
> can install an ABI-incompatible `gsl` and break `bcftools` (`libgsl.so.25: cannot open
> shared object file`).

---

## Testing

```bash
conda env create -f VC/envs/environment.yml
conda run --no-capture-output -n ngs-tools-v2 bash test/run_test.sh
```

The test runs steps 1–2 on hg38 chr20:10,000,001–12,000,000 (about 16 k read pairs
taken from the full run), skipping Funcotator, then checks:

- every stage produced its output (BQSR BAM, metrics, insert-size plot, VCFs, checkpoints);
- SNP and indel counts add up, and the filters only remove variants;
- **recall against the full-genome run is at least 90 %**, matching on CHROM/POS/REF/ALT.

Reference result: 931 raw calls (816 SNPs, 115 indels), **909 of 922 full-run calls
recovered (98.6 %)**, 301 SNPs and 40 indels in the final set, about 3 min on 8 cores.
GitHub Actions runs the same test on every push.

---

## Full run

```bash
# 1. Clone and create the environment
git clone https://github.com/coyenlab/ngs-variant-calling-demo.git
cd ngs-variant-calling-demo
conda env create -f VC/envs/environment.yml

# 2. Funcotator data sources (one-time, ~3 GB)
conda run -n ngs-tools-v2 gatk FuncotatorDataSourceDownloader \
    --germline --hg38 --validate-integrity --extract-after-download
export FUNCOTATOR_DATA=$PWD/funcotator_dataSources.v1.8.hg38.20230908g   # adjust to the extracted folder

# 3. Alignment and variant calling
#    Downloads reads, hg38 and dbSNP on the first run, then builds the indexes
#    (`bwa index` takes about 1 h).
conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/01_call_variants.sh

# 4. Filtering and annotation
conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/02_filter_annotate.sh

# 5. Extract one gene into TSV/CSV (default: NBPF1)
bash VC/scripts/03_curate_gene.sh NBPF1

# 6. Combined QC report (about 30 s)
conda run --no-capture-output -n ngs-tools-v2 bash VC/scripts/04_qc_report.sh
```

**Arguments and environment variables**
- `01_call_variants.sh [BASE_DIR] [DOWNLOAD]`: `BASE_DIR` defaults to the repo root,
  worked out from where the script lives. Set `DOWNLOAD=false` to skip downloads.
- `02_filter_annotate.sh [BASE_DIR]`: Funcotator data is read from `$FUNCOTATOR_DATA`.
  `SKIP_ANNOTATION=true` stops after filtering.
- `03_curate_gene.sh [GENE] [BASE_DIR]`: matches the HUGO symbol exactly (`NBPF1` does
  not match `NBPF10`).

---

## Outputs

| File | Description |
|---|---|
| `VC/reads/*_fastqc.html` | Read-quality reports |
| `VC/aligned_reads/alignment_metrics.txt`, `insert_size_metrics.txt`, `insert_size_histogram.pdf` | Picard alignment QC |
| `VC/results/raw_{snps,indels}.vcf` | HaplotypeCaller calls split by type |
| `VC/results/filtered_{snps,indels}.vcf` | Calls with site and genotype filters annotated |
| `VC/results/analysis-ready-{snps,indels}-filteredGT.vcf` | PASS sites with a PASS genotype |
| `VC/results/analysis-ready-*-filteredGT-functotated.vcf` | The same, annotated with Funcotator |
| `VC/results/output_{snps,indels}.table` | CHROM, POS, REF, ALT, AC, AN, DP, AF, FUNCOTATION |
| `VC/results/output_curated_variant.{tsv,csv}` | One gene: 9 variant columns + 52 named Funcotator fields, one row per ALT allele |
| `VC/qc/multiqc_report.html` | Combined QC: FastQC, BQSR, Picard, flagstat and bcftools stats in one page |

---

## Results (HG00096 / SRR062634, full genome)

📊 **[Interactive QC report (MultiQC)](https://htmlpreview.github.io/?https://github.com/coyenlab/ngs-variant-calling-demo/blob/main/VC/qc/multiqc_report.html)**:
read quality, base recalibration, alignment, insert size and variant statistics on one
page. You can also download [`VC/qc/multiqc_report.html`](VC/qc/multiqc_report.html) and
open it locally.

**Alignment**

| Metric | Value |
|---|---|
| Reads (R1 + R2) | 48,297,986 |
| Aligned | 99.66 % |
| Aligned in pairs | 99.85 % |
| Median insert size | 183 bp (MAD 13) |

**Variant counts after each filter**

| Stage | SNPs | Indels |
|---|---:|---:|
| HaplotypeCaller (raw) | 971,533 | 120,969 |
| Site filters PASS | 946,560 | 120,913 |
| **Genotype filters PASS (DP ≥ 3, GQ ≥ 10), final set** | **329,363** | **39,373** |

**Final SNP set**
- Ts/Tv = **1.92**. Whole-genome germline sets usually reach about 2.0–2.1, so the lower
  value suggests some false positives remain, as expected at this depth.
- Genotypes: 202,994 het, 126,122 hom-alt, 247 multi-allelic.
- Funcotator classes: IGR 138,888 · intron 117,233 · non-coding RNA 52,282 ·
  5′ flank 15,961 · 3′ UTR 3,028 · silent 783 · missense 750 · splice site 81 ·
  nonsense 18.
- NBPF1 example: 65 variant alleles (56 SNPs, 9 indels).

---

## Design decisions

**Hard filters, not VQSR.** VQSR needs many samples or large call sets to train its
model. For a single sample, GATK recommends hard filtering. The site thresholds follow
the GATK guidance:

| | SNPs | Indels |
|---|---|---|
| QD | < 2.0 | < 2.0 |
| FS | > 60.0 | > 200.0 |
| MQ | < 40.0 | n/a |
| SOR | > 4.0 | > 10.0 |
| MQRankSum | < −12.5 | n/a |
| ReadPosRankSum | < −8.0 | < −20.0 |

At this depth the indel `ReadPosRankSum` filter flags no sites (all 56 failing indels
fail on QD). It is kept as a safeguard for deeper data.

**Genotype depth filter sized to the coverage.** An earlier version required genotype
`DP ≥ 10`. On this dataset that kept only **7,213 of 946,560** PASS SNPs (0.8 %), and
the survivors came mostly from abnormally deep regions such as segmental duplications
and collapsed repeats, which is where artefacts gather. The threshold is now `DP ≥ 3`
(`gt_min_dp` at the top of `02_filter_annotate.sh`). `GQ ≥ 10` is now the stricter of
the two filters. Lowering it to 5 would keep about 525 k SNPs.

**Genotype-filter removal with GATK, not grep.** Filtered genotypes are set to no-call
and empty sites dropped (`SelectVariants --set-filtered-gt-to-nocall
--exclude-non-variants`). The original `grep -v DP_filter` approach was fragile and also
removed `##FILTER` header lines.

**Gene extraction handles multi-allelic sites.** Funcotator writes one annotation block
per ALT allele (`[...],[...]`). The extractor splits them so each row's annotation
matches its own allele. It matches the gene symbol exactly and keeps CHROM/POS/REF/ALT.

**Tested against real output.** The test slice comes from the full run, so the smoke
test checks that the pipeline reproduces the same calls (recall), not just that it
finishes.

**Resumable and relocatable.** Checkpoints make reruns cheap. All paths come from the
script location, so the repo works wherever it is cloned.

---

## Limitations

- **Low coverage.** At about 3× at variant sites, many heterozygous calls are
  uncertain. Treat per-genotype calls as provisional, and confirm any variant of
  interest by other means.
- **NBPF1 lies in a heavily duplicated region of chr1 (the 1q21 NBPF family).** Short
  reads map poorly there, so these calls are a demonstration of the extraction step,
  not candidate findings.
- **Single sample, whole genome, no intervals.** HaplotypeCaller runs single-threaded
  over the whole genome (about 16 h on this machine). There is no GVCF/joint-genotyping
  step.
- **The UCSC hg38 FASTA includes ALT contigs** (261), but BWA is run without ALT-aware
  post-processing.

---

## Possible improvements

- [x] Small test dataset plus CI (GitHub Actions: shellcheck + end-to-end smoke test)
- [x] GATK indel filter `ReadPosRankSum < -20.0`; read group `SM:HG00096`, `LB:SRR062634`
      (existing BAM/VCF headers renamed with `samtools reheader` / `bcftools reheader`)
- [x] **MultiQC** report combining FastQC, BQSR, Picard, flagstat and `bcftools stats`
- [ ] Port to **Snakemake or Nextflow** for parallelism, cluster execution and
      automatic resumption.
- [ ] **GVCF mode** (`-ERC GVCF`) plus `GenotypeGVCFs`, ready for more samples.
- [ ] Scatter HaplotypeCaller by chromosome with `-L` to cut the ~16 h runtime.
- [ ] Use the GATK resource-bundle `Homo_sapiens_assembly38.fasta` with ALT-aware
      alignment.
- [ ] For low-coverage data, consider **genotype imputation** against a reference panel
      (e.g. GLIMPSE with 1000G).

---

## Data sources and references

- Reads: 1000 Genomes Project, phase 3, HG00096, `SRR062634`
  (`ftp://ftp-trace.ncbi.nih.gov/1000genomes/ftp/phase3/data/HG00096/sequence_read/`)
- Reference: UCSC hg38 (`hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz`)
- Known sites: Broad hg38 resource bundle, dbSNP 138
- Annotation: GATK Funcotator germline data sources v1.8 (hg38, 2023-09-08)
- Van der Auwera & O'Connor, *Genomics in the Cloud* (O'Reilly, 2020); GATK Best
  Practices for germline short variant discovery
- The 1000 Genomes Project Consortium, *A global reference for human genetic
  variation*, Nature 526, 68–74 (2015)

## License

Code: [MIT](LICENSE). 1000 Genomes data is released without restriction; the reference
genome, dbSNP and Funcotator data sources have their own terms. The files in
`test/data/` are small subsets of those public datasets.
