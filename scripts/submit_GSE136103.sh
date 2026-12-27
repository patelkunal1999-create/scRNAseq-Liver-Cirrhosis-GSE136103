#!/bin/bash
#SBATCH --job-name=GSE136103-CD45
#SBATCH --partition=nodes
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/GSE136103_%j.out
#SBATCH --error=logs/GSE136103_%j.err
set -euo pipefail
module load apps/rstudio
cd "$HOME/scratch/GSE136103-CD45"
mkdir -p logs data results
if [ ! -f data/GSE136103_RAW.tar ]; then
  wget -O data/GSE136103_RAW.tar "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136103/suppl/GSE136103_RAW.tar"
fi
tar -tf data/GSE136103_RAW.tar > logs/tar_contents.txt
for gsm in GSM4041150 GSM4041153 GSM4041155 GSM4041158 GSM4041160 GSM4041161 GSM4041164 GSM4041166 GSM4041168 GSM4041169; do
  mkdir -p "data/$gsm"
  tar -xf data/GSE136103_RAW.tar -C "data/$gsm" --wildcards "${gsm}_*"
  for f in data/$gsm/${gsm}_*_barcodes.tsv.gz; do cp "$f" "data/$gsm/barcodes.tsv.gz"; done
  for f in data/$gsm/${gsm}_*_genes.tsv.gz; do cp "$f" "data/$gsm/features.tsv.gz"; done
  for f in data/$gsm/${gsm}_*_matrix.mtx.gz; do cp "$f" "data/$gsm/matrix.mtx.gz"; done
  ls -lh "data/$gsm"
done
Rscript GSE136103-CD45-analysis.R
