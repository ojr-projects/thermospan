#!/usr/bin/env bash
set -euo pipefail

SC="/home/oliver/code/Multicollis-maximalis/scratch/11_bridge_rna_biophysics/raw/donor_fastq"
mkdir -p "$SC"
cd "$SC"

dl_retry() {
  local out="$1"
  local url="$2"
  for a in $(seq 1 25); do
    if curl -4 -sSL -C - --speed-limit 10000 --speed-time 15 --max-time 600 -o "$out" "$url"; then
      if gzip -t "$out" 2>/dev/null; then
        return 0
      fi
    fi
    sleep 2
  done
  echo "FAILED: $out" >&2
  return 1
}

dl_retry "SRR25921750_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/050/SRR25921750/SRR25921750_1.fastq.gz"
dl_retry "SRR25921750_2.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/050/SRR25921750/SRR25921750_2.fastq.gz"
ls -lh SRR25921750_*.fastq.gz
