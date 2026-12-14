#!/usr/bin/env bash
set -euo pipefail

export GOMAXPROCS=6
WS="/home/oliver/code/Multicollis-maximalis/workspaces/11_bridge_rna_biophysics"
SC="/home/oliver/code/Multicollis-maximalis/scratch/11_bridge_rna_biophysics"
RAW_D="$SC/raw/donor_fastq"
PROC_D="$SC/processed"
PROC_CLD="/home/oliver/code/Multicollis-maximalis/scratch/cld319_bridge_rna_epistasis/processed"
mkdir -p "$RAW_D" "$PROC_D"

cd "$WS/go_probe"
/usr/local/go/bin/go build -o "$SC/go_probe_bin" .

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

# 1. Build donor UMI map from SRR25921750 (delete raw FASTQs immediately after!)
if [[ ! -s "$PROC_D/donor_umi_map.tsv" ]]; then
  dl_retry "$RAW_D/SRR25921750_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/050/SRR25921750/SRR25921750_1.fastq.gz"
  dl_retry "$RAW_D/SRR25921750_2.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/050/SRR25921750/SRR25921750_2.fastq.gz"
  "$SC/go_probe_bin" donor-map-umi \
    "$PROC_CLD/donor_5c_mismatches.tsv" \
    "$RAW_D/SRR25921750_1.fastq.gz" \
    "$RAW_D/SRR25921750_2.fastq.gz" \
    "$PROC_D/donor_umi_map.tsv"
  rm -f "$RAW_D/SRR25921750_1.fastq.gz" "$RAW_D/SRR25921750_2.fastq.gz"
fi

# 2. Download Donor Screen R1 replicates (ctrl1=49, ctrl2=48, rec1=47, rec2=46; ~3.5 GB total)
dl_retry "$RAW_D/SRR25921749_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/049/SRR25921749/SRR25921749_1.fastq.gz"
dl_retry "$RAW_D/SRR25921748_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/048/SRR25921748/SRR25921748_1.fastq.gz"
dl_retry "$RAW_D/SRR25921747_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/047/SRR25921747/SRR25921747_1.fastq.gz"
dl_retry "$RAW_D/SRR25921746_1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR259/046/SRR25921746/SRR25921746_1.fastq.gz"

"$SC/go_probe_bin" donor-count-screen \
  "$PROC_D/donor_umi_map.tsv" \
  "$RAW_D/SRR25921749_1.fastq.gz" \
  "$RAW_D/SRR25921748_1.fastq.gz" \
  "$RAW_D/SRR25921747_1.fastq.gz" \
  "$RAW_D/SRR25921746_1.fastq.gz" \
  "$WS/splits/donor_splits.tsv" \
  "$PROC_D/donorscreen_replicates.tsv"

rm -rf "$RAW_D"
ls -lh "$PROC_D/donorscreen_replicates.tsv"
