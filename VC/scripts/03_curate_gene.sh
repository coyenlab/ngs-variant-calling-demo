#!/bin/bash
# Extract Funcotator-annotated variants for one gene into TSV and CSV tables.
#
# Usage: 03_curate_gene.sh [GENE] [BASE_DIR]
#   GENE      HUGO symbol to match exactly (default: NBPF1; NBPF10 etc. are NOT matched)
#   BASE_DIR  project root (default: two levels above this script)
#
# Reads    VC/results/output_{snps,indels}.table   (from VariantsToTable, with CHROM/POS/REF/ALT)
#          VC/results/analysis-ready-snps-filteredGT-functotated.vcf (for Funcotation field names)
# Writes   VC/results/output_curated_variant.tsv and .csv
#          One row per (variant, ALT allele) whose Funcotator gene symbol equals GENE.
#
# Replaces the old results/csv_ouput.sh and tsv_ouput.sh, which used the raw ##INFO
# line as a header (column count mismatch), dropped CHROM/POS/REF/ALT, matched gene
# names by substring, and ignored multi-allelic records.

set -euo pipefail

gene="${1:-NBPF1}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base_dir="${2:-$(dirname "$(dirname "${script_dir}")")}"
results="${base_dir}/VC/results"
header_vcf="${results}/analysis-ready-snps-filteredGT-functotated.vcf"
out_tsv="${results}/output_curated_variant.tsv"
out_csv="${results}/output_curated_variant.csv"

[[ -f "${header_vcf}" ]] || { echo "ERROR: ${header_vcf} not found" >&2; exit 1; }

# Funcotation field names, one per line
fields_file="$(mktemp)"
trap 'rm -f "${fields_file}"' EXIT
grep -m1 '^##INFO=<ID=FUNCOTATION' "${header_vcf}" \
    | sed -e 's/.*Funcotation fields are: //' -e 's/">$//' \
    | tr '|' '\n' > "${fields_file}"

tables=()
for t in snps indels; do
    f="${results}/output_${t}.table"
    if [[ -f "$f" ]]; then
        head -1 "$f" | grep -q $'^CHROM\tPOS\tREF\tALT\t' \
            || { echo "ERROR: $f lacks CHROM/POS/REF/ALT columns; rerun the Extract_Fields_To_Table step" >&2; exit 1; }
        tables+=("$f")
    fi
done
[[ ${#tables[@]} -gt 0 ]] || { echo "ERROR: no output_*.table files in ${results}" >&2; exit 1; }

awk -v gene="${gene}" -v out_tsv="${out_tsv}" -v out_csv="${out_csv}" '
function csvq(s) { if (s ~ /[",]/) { gsub(/"/, "\"\"", s); return "\"" s "\"" } return s }
function emit(line,   n, c, i, out) {
    print line > out_tsv
    n = split(line, c, "\t"); out = csvq(c[1])
    for (i = 2; i <= n; i++) out = out "," csvq(c[i])
    print out > out_csv
}
BEGIN { FS = OFS = "\t" }
FNR == NR { names[++nf] = $0; next }              # first file: field names
FNR == 1 {                                        # each table header
    if (!printed) {
        h = "CHROM\tPOS\tREF\tALT\tTYPE\tAC\tAN\tDP\tAF"
        for (i = 1; i <= nf; i++) h = h "\t" names[i]
        emit(h); printed = 1
    }
    for (i = 1; i <= NF; i++) col[$i] = i
    type = (FILENAME ~ /indels/) ? "INDEL" : "SNP"
    next
}
{
    na = split($col["ALT"], alt, ",")
    f = $col["FUNCOTATION"]; sub(/^\[/, "", f); sub(/\]$/, "", f)
    np = split(f, per_allele, /\],\[/)
    for (a = 1; a <= np; a++) {
        nv = split(per_allele[a], v, "|")
        if (v[1] != gene) continue
        line = $col["CHROM"] OFS $col["POS"] OFS $col["REF"] OFS alt[a] OFS type OFS \
               $col["AC"] OFS $col["AN"] OFS $col["DP"] OFS $col["AF"]
        for (i = 1; i <= nf; i++) line = line OFS (i <= nv ? v[i] : "")
        emit(line); hits++
    }
}
END { printf "%s: %d variant allele(s) written to %s and .csv\n", gene, hits, out_tsv > "/dev/stderr" }
' "${fields_file}" "${tables[@]}"
