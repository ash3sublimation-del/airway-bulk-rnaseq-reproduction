#!/usr/bin/env bash
set -euo pipefail
trap 'printf "Step failed at line %s. See output above and the logs directory.\n" "$LINENO" >&2' ERR

cd "$(dirname -- "${BASH_SOURCE[0]}")/.."
stage=${1:-all}
threads=${THREADS:-4}
out=results/reproduced/fastq
genome=references/genome/Homo_sapiens.GRCh38.dna.primary_assembly.fa
gtf=references/annotation/Homo_sapiens.GRCh38.113.gtf
index=references/hisat2/GRCh38_primary
splice_sites=references/annotation/GRCh38.113.splice_sites.txt
ensembl=https://ftp.ensembl.org/pub/release-113
mapfile -t runs < <(awk -F '\t' 'NR > 1 && $4 == "yes" {print $1}' metadata/samples.tsv)
if (( ${#runs[@]} == 0 )); then
  printf 'No FASTQ samples selected in metadata/samples.tsv.\n' >&2
  exit 1
fi

mkdir -p data/{raw,clean} references/{genome,annotation,hisat2} logs \
  "$out"/{fastqc,fastqc_clean,fastp,alignment,counts}

download_fastq() {
  while IFS=$'\t' read -r run mate filename bytes md5 url; do
    [[ "$run" != run_accession ]] || continue
    target="data/raw/$filename"
    if [[ -f "$target" ]]; then
      candidate=$target
    else
      candidate="$target.part"
      # An interrupted transfer below the expected length can be resumed.
      if [[ ! -f "$candidate" ]] || (( $(stat -c '%s' "$candidate") < bytes )); then
        curl --fail --location --continue-at - --retry 3 --connect-timeout 30 \
          "$url" --output "$candidate"
      fi
    fi
    if [[ "$(stat -c '%s' "$candidate")" != "$bytes" ]] ||
      ! printf '%s  %s\n' "$md5" "$candidate" | md5sum -c -; then
      printf 'Size or MD5 mismatch: %s. Move the failed file aside before retrying.\n' "$candidate" >&2
      return 1
    fi
    if [[ "$candidate" != "$target" ]]; then
      mv -- "$candidate" "$target"
    fi
  done < metadata/fastq_manifest.tsv
}

raw_qc() {
  local -a files=()
  for run in "${runs[@]}"; do
    files+=("data/raw/${run}_"{1,2}.fastq.gz)
  done
  fastqc --threads 2 --outdir "$out/fastqc" "${files[@]}"
  multiqc --force "$out/fastqc" --outdir "$out/multiqc_raw"
}

trim_reads() {
  local -a files=()
  for run in "${runs[@]}"; do
    printf 'Trimming %s\n' "$run"
    fastp -i "data/raw/${run}_1.fastq.gz" -I "data/raw/${run}_2.fastq.gz" \
      -o "data/clean/${run}_1.clean.fastq.gz" -O "data/clean/${run}_2.clean.fastq.gz" \
      --detect_adapter_for_pe --qualified_quality_phred 20 \
      --unqualified_percent_limit 40 --n_base_limit 5 --length_required 30 \
      --thread "$threads" --html "$out/fastp/${run}.fastp.html" \
      --json "$out/fastp/${run}.fastp.json"
    files+=("data/clean/${run}_"{1,2}.clean.fastq.gz)
  done
  fastqc --threads 2 --outdir "$out/fastqc_clean" "${files[@]}"
  multiqc --dirs --force "$out/fastqc" "$out/fastqc_clean" --outdir "$out/multiqc_compare"
}

fetch_reference() {
  local url=$1 target=$2
  [[ ! -s "$target" ]] || return 0
  if [[ ! -s "$target.gz" ]]; then
    curl --fail --location --retry 3 --connect-timeout 30 "$url" --output "$target.gz.part"
    gzip -t "$target.gz.part"
    mv -- "$target.gz.part" "$target.gz"
  fi
  gzip -dc "$target.gz" > "$target.part"
  mv -- "$target.part" "$target"
}

build_reference() {
  fetch_reference "$ensembl/fasta/homo_sapiens/dna/${genome##*/}.gz" "$genome"
  fetch_reference "$ensembl/gtf/homo_sapiens/${gtf##*/}.gz" "$gtf"
  printf 'Building HISAT2 index. Progress is in logs/hisat2-build.log.\n'
  hisat2-build -p "$threads" "$genome" "$index" > logs/hisat2-build.log 2>&1
  hisat2_extract_splice_sites.py "$gtf" > "$splice_sites.part"
  mv -- "$splice_sites.part" "$splice_sites"
}

align_reads() {
  local bam
  for run in "${runs[@]}"; do
    printf 'Aligning %s\n' "$run"
    bam="$out/alignment/${run}.sorted.bam"
    hisat2 -p "$threads" -x "$index" --known-splicesite-infile "$splice_sites" \
      -1 "data/clean/${run}_1.clean.fastq.gz" -2 "data/clean/${run}_2.clean.fastq.gz" \
      2> "logs/${run}.hisat2.log" |
      samtools sort -@ 2 -m 512M -O BAM -o "$bam.part" 2> "logs/${run}.samtools_sort.log"
    samtools quickcheck -v "$bam.part"
    samtools index "$bam.part" "$bam.bai.part"
    mv -- "$bam.part" "$bam"
    mv -- "$bam.bai.part" "$bam.bai"
  done
}

count_fragments() {
  for run in "${runs[@]}"; do
    printf 'Counting %s\n' "$run"
    summary="$out/counts/${run}.counts.txt.summary"
    counts="$out/counts/${run}.counts.txt"
    featureCounts -T "$threads" -p --countReadPairs -s 0 -t exon -g gene_id \
      -a "$gtf" -o "$counts" "$out/alignment/${run}.sorted.bam"
    assigned=$(awk -F '\t' '$1 == "Assigned" {print $2}' "$summary")
    counted=$(awk -F '\t' 'NR > 2 {total += $NF} END {printf "%.0f\n", total}' "$counts")
    if [[ "$assigned" != "$counted" ]]; then
      printf 'Assigned and count-table total differ for %s.\n' "$run" >&2
      return 1
    fi
    cat "$summary"
  done
}

case "$stage" in
  download) download_fastq ;;
  qc) raw_qc ;;
  trim) trim_reads ;;
  reference) build_reference ;;
  align) align_reads ;;
  count) count_fragments ;;
  all)
    download_fastq
    raw_qc
    trim_reads
    build_reference
    align_reads
    count_fragments
    ;;
  *)
    printf 'Usage: bash scripts/run_fastq.sh [all|download|qc|trim|reference|align|count]\n' >&2
    exit 2
    ;;
esac
