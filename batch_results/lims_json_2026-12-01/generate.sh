#!/bin/bash
# 7 run 의 HTML + LIMS JSON 을 11-27 리포트와 **같은 인자**로 재생성한다.
# --sample-map 값은 기존 리포트의 "샘플명 출처" 대조표에서 그대로 가져왔다.
set -euo pipefail
cd /data_4tb/hifi-human-wgs-wdl-custom
PY=/home/ygkim/program/anaconda3/envs/wgs-tertiary-pipeline/bin/python
S=scripts/pacbio_rawdata_qc.py
OUT="${1:?출력 디렉터리를 주십시오}"
mkdir -p "$OUT"
# 재생성 시: generate.sh <dir> --revision 2 --revision-note "<이유>"
shift
REV=("$@")
R=/data24/raw/pacbio

# 01월 사람 WGS 2 run (리포트 합본 1개, JSON 2개). 사람 유전체 3.1 Gb,
# 깊이 요구가 정해지지 않아 coverage 판정은 끈다.
$PY $S --run-dir $R/r84285_20260108_080127 $R/r84285_20260113_075724 \
  --genome-size 3.1 --coverage-thresholds none \
  --sample-map 1_A01=13_KIM_TG 1_B01=14_LEE_NY 1_C01=20_LEE_DK \
  --output "$OUT/QC_Report_rawdata_r84285_20260108_20260113.html" --json-out "$OUT" "${REV[@]}"

# 02월 마우스 TG 1차
$PY $S --run-dir $R/r84285_20260219_052427 --genome-size 2.7 \
  --sample-map 1_A01=TG-6102 1_B01=TG-6283 1_C01=TG-6425 1_D01=TG-6903 \
  --output "$OUT/QC_Report_rawdata_r84285_20260219.html" --json-out "$OUT" "${REV[@]}"

# 03~04월 마우스 3 run
$PY $S --run-dir $R/r84285_20260326_071034 --genome-size 2.7 \
  --sample-map 1_A01=Ctrl1 1_B01=Exp1-1 1_C01=Exp2-1 1_D01=Exp3-1 \
  --output "$OUT/QC_Report_rawdata_r84285_20260326.html" --json-out "$OUT" "${REV[@]}"
$PY $S --run-dir $R/r84285_20260402_061807 --genome-size 2.7 \
  --sample-map 1_A01=Ctrl-2 1_B01=Exp1-2 1_C01=Exp2-2 1_D01=Exp3-2 \
  --output "$OUT/QC_Report_rawdata_r84285_20260402.html" --json-out "$OUT" "${REV[@]}"
$PY $S --run-dir $R/r84285_20260408_043522 --genome-size 2.7 \
  --sample-map 1_A01=Ctrl-3 1_B01=Exp1-3 1_C01=Exp2-3 1_D01=Exp3-3 \
  --output "$OUT/QC_Report_rawdata_r84285_20260408.html" --json-out "$OUT" "${REV[@]}"

# 11월 마우스 TG 2차. 1_B01 만 LIMS 등록명으로 덮어쓴다
# (2026-12-02 LIMS 회신: camk-cre → CaMKII-Cre). 나머지 3웰은 등록명과
# 일치하므로 웰 metadata 를 그대로 쓴다.
$PY $S --run-dir /data_4tb/pacbio_rawdata/r84285_20261124_025446 --genome-size 2.7 \
  --sample-rename 1_B01=CaMKII-Cre \
  --output "$OUT/QC_Report_rawdata_r84285_20261124.html" --json-out "$OUT" "${REV[@]}"
