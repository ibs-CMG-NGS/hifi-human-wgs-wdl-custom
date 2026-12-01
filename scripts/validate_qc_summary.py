#!/usr/bin/env python3
"""`qc_summary_<run_id>.json` 이 LIMS schema 1.0 과 맞는지 검사한다.

LIMS 요청서 §5 의 **1단계(형식)와 3단계(내부 일관성)** 를 생성 측에서 미리
돌린다. 2단계(HTML 대조)는 `compare_qc_summary_html.py` 가 한다.

**왜 키 집합을 전부 적어 두는가.** 첫 납품(2026-12-01)이 `run.description` 을
`run.run_description` 으로 낸 것 하나 때문에 7개 전부 반려됐다. 그때 쓴 검사는
`run` 에서 `run_id` 와 `instrument_serial` 두 개만 확인해서 이름이 틀린 것을
잡지 못했다. 그래서 여기서는 **빠진 키와 예상 밖의 키를 둘 다** 보고한다 —
이름을 틀리면 "누락" 과 "예상 밖" 이 짝으로 나온다.

    python3 validate_qc_summary.py <dir | file...>

종료 코드 0 = 통과, 1 = 불일치, 2 = 검사가 성립하지 않음(대상이 없음 등).
"""

import glob
import json
import os
import sys

SCHEMA_VERSION = "1.0"

# ── schema 1.0 의 확정된 키 ────────────────────────────────────────────────
# 요청서 2026-12-01 §3 + 답신 같은 날(삭제 3건·신설 1건·추가 11건)
# + 검증 회신 2026-12-02 (`bio_sample_name_is_placeholder` 선택 필드 수용).

META = {
    "schema_version", "generator", "generator_commit", "generated_at",
    "revision", "revision_note", "spec_reference", "genome_size_gb",
    "coverage_thresholds", "thresholds",
}
RUN = {
    "run_id", "run_name", "description", "instrument_serial", "started_at",
    "instrument_software_version", "smrtlink_version", "chemistry",
    "sequencing_plate_lot", "zmw_total", "zmw_failed_snr", "zmw_failed_dme",
    "lims_import",
}
CELL = {
    "well", "movie_name", "cell_lot", "cell_serial", "cell_expiration_date",
    "sequencing_plate_expiration_date", "sequencing_plate_active_hours",
    "sequencing_plate_active_hours_limit", "movie_time_grade", "movie_time_hr",
    "movie_length_min", "on_plate_loading_pm", "declared_insert_kb",
    "control_template_kb", "zmw_p0_pct", "zmw_p1_pct", "zmw_p2_pct",
    "zmw_p1_status", "control_reads", "control_reads_status",
    "control_rl_mean_kb", "control_rl_status", "control_concordance_mean_pct",
    "control_concordance_mode_pct", "control_concordance_status",
    "hifi_yield_total_gb", "barcoded_pct",
}
SAMPLE = {
    "well", "barcode", "sample_name", "sample_name_metadata",
    "sample_name_source", "sample_name_diff", "bio_sample_name",
    "bio_sample_name_is_placeholder", "lims_import", "overall_status",
    "hifi_reads_m", "hifi_yield_gb", "hifi_yield_status", "coverage_x",
    "coverage_status", "read_length_mean_kb", "read_length_status",
    "read_length_n50_kb", "rl_insert_pct", "read_quality_median_qv",
    "read_quality_status", "q30_pct", "q30_status", "missing_adapter_pct",
    "missing_adapter_status", "mean_passes",
}
# schema 1.0 에 없지만 LIMS 가 "빼지 않아도 된다" 고 한 필드 (읽지 않는다).
EXTRA_OK = {"meta": {"html_report"}, "run": {"chemistry_version"}}

STATUS = {"PASS", "WARNING", "FAIL", "NA"}
RANK = {"FAIL": 3, "WARNING": 2, "PASS": 1, "NA": 0}
# 값 + 판정 쌍. 판정을 meta.thresholds 로 다시 계산해 대조한다.
JUDGED = [
    ("hifi_yield_gb", "hifi_yield_status"),
    ("coverage_x", "coverage_status"),
    ("read_length_mean_kb", "read_length_status"),
    ("read_quality_median_qv", "read_quality_status"),
    ("q30_pct", "q30_status"),
    ("missing_adapter_pct", "missing_adapter_status"),
]
NUMERIC_SUFFIX = ("_pct", "_kb", "_gb", "_hr", "_pm", "_min", "_hours", "_x", "_m")


def recompute(value, spec):
    """meta.thresholds 로 판정을 다시 계산한다 (LIMS 3단계와 같은 방식)."""
    if value is None:
        return "NA"
    direction = spec["direction"]
    ok = spec["pass"]
    warn = spec.get("warning")
    if direction == "range":
        if ok[0] <= value <= ok[1]:
            return "PASS"
        if warn and warn[0] <= value <= warn[1]:
            return "WARNING"
        return "FAIL"
    if direction == "higher":
        if value >= ok:
            return "PASS"
        return "WARNING" if warn is not None and value >= warn else "FAIL"
    if value <= ok:
        return "PASS"
    return "WARNING" if warn is not None and value <= warn else "FAIL"


def check_keys(where, got, required, extra_ok, fails):
    missing = required - got
    unexpected = got - required - extra_ok
    if missing:
        fails.append(f"{where}: 키 누락 {sorted(missing)}")
    if unexpected:
        fails.append(f"{where}: 예상 밖의 키 {sorted(unexpected)}"
                     " — 이름을 틀렸을 수 있다")


def validate(path, fails):
    tag = os.path.basename(path)
    with open(path, encoding="utf-8") as f:
        raw = f.read()
    if raw.startswith("﻿"):
        fails.append(f"{tag}: BOM 이 있다 (요청서 §2: BOM 없는 UTF-8)")
    doc = json.loads(raw)

    if set(doc) != {"meta", "run", "cells", "samples"}:
        fails.append(f"{tag}: 최상위 키가 {sorted(doc)}")
        return 0, 0

    meta, run = doc["meta"], doc["run"]
    check_keys(f"{tag}/meta", set(meta), META, EXTRA_OK["meta"], fails)
    check_keys(f"{tag}/run", set(run), RUN, EXTRA_OK["run"], fails)

    if meta.get("schema_version") != SCHEMA_VERSION:
        fails.append(f"{tag}: schema_version={meta.get('schema_version')!r}")
    if meta.get("revision", 0) > 1 and not meta.get("revision_note"):
        fails.append(f"{tag}: revision>1 인데 revision_note 가 없다")

    run_id = run.get("run_id")
    if tag != f"qc_summary_{run_id}.json":
        fails.append(f"{tag}: 파일명이 run_id({run_id}) 와 다르다 — "
                     "요청서 §2: run 하나 = 파일 하나")

    wells = {c.get("well") for c in doc["cells"]}
    if len(wells) != len(doc["cells"]):
        fails.append(f"{tag}: cells[] 에 같은 well 이 여러 번 나온다")

    for cell in doc["cells"]:
        where = f"{tag}/{cell.get('well')}"
        check_keys(where, set(cell), CELL, set(), fails)
        for key, value in cell.items():
            if key.endswith("_status") and value not in STATUS:
                fails.append(f"{where}: {key}={value!r} 가 판정 어휘 밖")
            if (key.endswith(NUMERIC_SUFFIX) and value is not None
                    and (isinstance(value, bool) or not isinstance(value, (int, float)))):
                fails.append(f"{where}: {key}={value!r} 가 JSON number 가 아니다")
        length = cell.get("movie_length_min")
        if length is not None and cell.get("movie_time_hr") != round(length / 60):
            fails.append(f"{where}: movie_time_hr={cell.get('movie_time_hr')} 인데 "
                         f"실측 {length} min = {length / 60:.2f} hr")
        prods = [cell.get("zmw_p0_pct"), cell.get("zmw_p1_pct"), cell.get("zmw_p2_pct")]
        if None not in prods and abs(sum(prods) - 100) > 0.1:
            # 허용오차 0.1: P1 은 HTML 과 같은 1자리, P2 는 2자리로 내보내므로
            # 합이 정확히 100.00 이 되지 않는다.
            fails.append(f"{where}: P0+P1+P2={sum(prods):.3f}")
        rl, template = cell.get("control_rl_mean_kb"), cell.get("control_template_kb")
        if rl and template:
            npass = rl / template
            # LIMS 검증 회신 2026-12-02: <2 또는 >30 은 단위 오류로 반려.
            if not 2 <= npass <= 30:
                fails.append(f"{where}: control pass 수 {npass:.1f} — 단위 오류")

    for sample in doc["samples"]:
        where = f"{tag}/{sample.get('well')}/{sample.get('barcode')}"
        check_keys(where, set(sample), SAMPLE, set(), fails)
        if sample.get("well") not in wells:
            fails.append(f"{where}: samples[].well 이 cells[] 에 없다")
        if sample.get("sample_name_source") not in {"metadata", "override"}:
            fails.append(f"{where}: sample_name_source="
                         f"{sample.get('sample_name_source')!r}")
        if sample.get("sample_name_diff") not in {None, "notation", "different_sample"}:
            fails.append(f"{where}: sample_name_diff="
                         f"{sample.get('sample_name_diff')!r}")

        for metric, status_key in JUDGED:
            spec = meta["thresholds"].get(metric)
            if spec is None:
                if sample.get(status_key) != "NA":
                    fails.append(f"{where}: {status_key}={sample.get(status_key)} "
                                 "인데 meta.thresholds 에 기준이 없다")
                continue
            expected = recompute(sample.get(metric), spec)
            if sample.get(status_key) != expected:
                fails.append(f"{where}: {status_key}={sample.get(status_key)} "
                             f"재계산={expected} (값 {sample.get(metric)})")

        cell = next(c for c in doc["cells"] if c.get("well") == sample.get("well"))
        statuses = [v for k, v in sample.items()
                    if k.endswith("_status") and k != "overall_status"]
        statuses += [v for k, v in cell.items() if k.endswith("_status")]
        worst = max(statuses, key=lambda s: RANK.get(s, 0)) if statuses else "NA"
        if sample.get("overall_status") != worst:
            fails.append(f"{where}: overall_status={sample.get('overall_status')} "
                         f"!= 개별 판정 최악값 {worst}")

    for well in wells:
        total = next(c.get("hifi_yield_total_gb") for c in doc["cells"]
                     if c.get("well") == well)
        summed = sum(s.get("hifi_yield_gb") or 0 for s in doc["samples"]
                     if s.get("well") == well)
        if total is not None and summed > total + 0.15:
            fails.append(f"{tag}/{well}: Σ samples {summed} > cell total {total}")

    return len(doc["cells"]), len(doc["samples"])


def main(argv):
    targets = []
    for arg in argv:
        if os.path.isdir(arg):
            targets += sorted(glob.glob(os.path.join(arg, "qc_summary_*.json")))
        else:
            targets.append(arg)
    if not targets:
        print("검사할 파일이 없다 — 검증이 성립하지 않는다", file=sys.stderr)
        return 2

    fails = []
    cells = samples = 0
    for path in targets:
        n_cells, n_samples = validate(path, fails)
        cells += n_cells
        samples += n_samples
    print(f"파일 {len(targets)}개 · cells {cells}개 · samples {samples}개 검사")

    if fails:
        print(f"\n❌ 불일치 {len(fails)}건")
        for message in fails:
            print(f"  - {message}")
        return 1
    print("\n✅ 1단계(형식) · 3단계(내부 일관성) 통과")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
