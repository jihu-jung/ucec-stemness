#!/usr/bin/env bash
# 데이터 확보 스크립트 (2026-12-02 실행분 재현용)
# 실행 위치: 프로젝트 루트(ucec-stemness). 실제 실행은 네트워크가 열린 클라우드 작업공간에서 함
# 받은 뒤 data/raw/md5sums_raw.devicepaths.txt로 무결성 확인: (cd data/raw && md5sum -c md5sums_raw.devicepaths.txt)
set -euo pipefail
OUT=data/raw

# 1) cBioPortal datahub: ucec_tcga_pan_can_atlas_2018 (GitHub, 메타=raw, 데이터=Git LFS media)
T=$OUT/tcga/cbioportal_ucec_pancan; mkdir -p "$T"
R=https://raw.githubusercontent.com/cBioPortal/datahub/master/public/ucec_tcga_pan_can_atlas_2018
M=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ucec_tcga_pan_can_atlas_2018
for f in meta_study.txt meta_clinical_patient.txt meta_clinical_sample.txt meta_mrna_seq_v2_rsem.txt; do curl -sf -o "$T/$f" "$R/$f"; done
for f in data_clinical_patient.txt data_clinical_sample.txt data_mrna_seq_v2_rsem.txt; do curl -sf -o "$T/$f" "$M/$f"; done
date -u +%Y-%m-%dT%H:%M:%SZ > "$T/download_time_utc.txt"

# 2) GEO GSE173682: 자궁내막 종양 scRNA-seq 5개 샘플만 (난소 샘플·scATAC 제외)
S=$OUT/scrna/GSE173682; G=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5276nnn
declare -A IDS=([GSM5276933]=3533EL [GSM5276934]=3571DL [GSM5276935]=36186L [GSM5276936]=36639L [GSM5276937]=366C5L)
for g in "${!IDS[@]}"; do id=${IDS[$g]}; d="$S/${g}_$id"; mkdir -p "$d"
  for k in barcodes features; do curl -sf -o "$d/${g}_${k}-$id.tsv.gz" "$G/$g/suppl/${g}_${k}-$id.tsv.gz"; done
  curl -sf -o "$d/${g}_matrix-$id.mtx.gz" "$G/$g/suppl/${g}_matrix-$id.mtx.gz"
done
date -u +%Y-%m-%dT%H:%M:%SZ > "$S/download_time_utc.txt"
