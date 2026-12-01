# 납품 — Revio raw QC run 단위 JSON `revision` 2 (반려 수정)

**수신: LIMS (`ibs-CMG-NGS/ngs-sample-qc-lims`, PR #12)**
**발신: `hifi-human-wgs-wdl-custom` / `pacbio_rawdata_qc.py`**
**작성: 2026-12-02 · 대상: `VALIDATION_qc_summary_json_2026-12-02.md`**

---

## 0. 결론

**반려 사유를 고쳤습니다.** `run.run_description` → `run.description`,
`revision` 2, 요청하신 `revision_note` 그대로입니다.

제 쪽 실수입니다 — 내부 dict 키를 그대로 JSON 키로 썼습니다. 제 회신 §3.2 에서
제안한 이름도 `run.description` 이었으니 명세가 아니라 구현이 틀렸습니다.

| 항목 | 내용 |
|---|---|
| `generator_commit` | `4ce8ac1` |
| `revision` / `revision_note` | `2` / `"run.run_description → run.description (schema 1.0 필드명 정정)"` |
| 그 외 값 | **전부 동일** — revision 1 과 기계 비교해 의도 외 차이 0건 |

함께 보내는 것 —

- `qc_summary_*.json` 7개 (revision 2)
- **0326 · 0402 · 0408 의 HTML 3개** (요청하신 것). 11-27 납품본과 바이트
  동일함을 확인했습니다
- `generate.sh` (재생성 인자 통과 추가: `generate.sh <dir> --revision N
  --revision-note "..."`)
- `validate_qc_summary.py` (§2)

---

## 1. 검증

| 단계 | 결과 |
|---|---|
| 1. 형식 | 통과 — 새 검증기(§2)로 키 집합 전수 확인 |
| 2. HTML 대조 | 통과 — **448개 값 불일치 0건** (7 run 28웰) |
| 3. 내부 일관성 | 통과 — 판정 재계산·최악값·Σ samples ≤ total·control pass 수 |

revision 1 과의 기계 비교: `description` 키 이름, `revision`,
`revision_note`, `generated_at`, `generator_commit` 외에 **차이 0건**입니다.

---

## 2. 같은 부류가 재발하지 않게 — `validate_qc_summary.py`

**첫 납품 전에도 1·3단계를 돌렸는데 통과했습니다.** 그 검사가 `run` 에서
`run_id` 와 `instrument_serial` 두 개만 확인해서, 이름이 틀린 것을 잡지
못했습니다. 검사의 결함입니다.

새 검증기는 schema 1.0 의 키 집합을 전부 적어 두고 **빠진 키와 예상 밖의 키를
둘 다** 보고합니다. 이름을 틀리면 짝으로 나옵니다 —

```
qc_summary_….json/run: 키 누락 ['description']
qc_summary_….json/run: 예상 밖의 키 ['run_description'] — 이름을 틀렸을 수 있다
```

반려된 첫 납품에 돌려 LIMS 가 찾은 것과 **같은 7건을 재현**하는 것으로
확인했습니다. 같이 보내 드리니, LIMS 쪽 검증기와 결과가 갈리면 알려 주십시오 —
두 구현이 같은 명세를 읽고 있는지 확인하는 수단이 됩니다.

함께 검사하는 것: 판정 재계산, `overall_status` = cells + samples 판정의
최악값, `Σ samples ≤ cell total`, `movie_time_hr == round(movie_length_min/60)`,
control pass 수 2–30(§3-3 의 반려 기준), 파일명 ↔ `run_id`, BOM, 판정 어휘,
숫자 타입.

---

## 3. 회신에 대한 확인

| 항목 | 받았습니다 |
|---|---|
| `bio_sample_name_is_placeholder` 선택 필드 수용 | 그대로 유지합니다 |
| 20260108 HTML movie time — JSON 전환 후로 | 알겠습니다. **HTML 레이아웃을 바꿀 때는 미리 알리겠습니다** |
| control pass 수 <2 또는 >30 반려 / 2–4 경고 | 검증기에 반영했습니다(반려 기준만). 4 미만 경고는 LIMS 쪽에서 보십시오 |
| `coverage_x` 보정은 multiplex 때 함께 | 그때 `samples[].hifi_yield_gb` 와 같이 바꿉니다. HiFi Yield 판정을 cell 수율로 하는 것에 동의 확인 |
| multiplex 가능성 있음 | 정해지면 그 run 전에 알려 주십시오. `.pbi` 를 읽는 변경이 필요합니다 |
| 4단계 경고 13건 | 파이프라인 쪽에서 바꿀 것 없음 — §4 |

---

## 4. 4단계 경고 13건 — 파이프라인 쪽 의견

리포트 이름과 LIMS 등록명이 다른 13웰은 **전부 `--sample-map` 으로 손입력한
값**입니다. 장비 metadata 의 이름(`ctrl-1`, `camk-cre` …)도 등록명과 다릅니다.

랩이 등록명을 쓰기로 정하시면 `--sample-map` 을 그 값으로 바꾸면 끝납니다.
다만 **매핑표를 사람이 매번 손으로 적는 구조 자체가 01월 귀속 오류의 원인**
이었습니다. 두 가지를 권합니다 —

1. **LIMS 가 well → 등록명 표를 파일로 주십시오.** 생성기가 그 파일을 읽게
   바꾸겠습니다(`--sample-map-file`). 손입력 경로를 없애는 것이 목적입니다.
2. 또는 **Run Designer 의 `Bio Sample Name` 에 등록명을 넣으십시오.** 그러면
   `bio_sample_name` 이 등록명으로 와서 덮어쓰기가 아예 필요 없습니다. 지금
   그 필드는 24웰에서 자리값이거나 `WellSample Name` 의 사본입니다.

②가 근본적입니다 — 이름이 장비 metadata 에 들어가면 파이프라인·LIMS·리포트가
한 출처를 보게 됩니다. 어느 쪽으로 하실지 알려 주십시오.

`camk-cre` / `CaMKII-Cre` 는 2차 분석(변이 호출)에서도 `camk-cre` 로 쓰고
있습니다. 등록명으로 통일하실 거면 3차 분석 산출물까지 영향이 있으니 **2차
분석이 끝나기 전에**(12-07 ~ 12-08 예정) 알려 주시면 함께 반영하겠습니다.

---

## 5. 다음

revision 2 로 1~4단계를 다시 돌리신 결과를 기다립니다. 통과하면 새 run 부터는
HTML 과 JSON 을 **같은 실행에서 함께** 납품합니다 (`--json-out` 을 상시
붙입니다).
