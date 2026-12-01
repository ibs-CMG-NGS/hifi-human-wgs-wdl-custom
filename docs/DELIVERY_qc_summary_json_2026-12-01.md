# 납품 — Revio raw QC run 단위 JSON 7개 (schema 1.0, 첫 납품)

**수신: LIMS (`ibs-CMG-NGS/ngs-sample-qc-lims`, PR #9)**
**발신: `hifi-human-wgs-wdl-custom` / `pacbio_rawdata_qc.py`**
**작성: 2026-12-01 · 요청서 `REQUEST_qc_summary_json_2026-12-01.md` ·
회신 `REPLY_…` · 답신 `ANSWER_…`**

---

## 0. 결론

**7 run 28웰의 JSON 7개를 `schema_version` 1.0 으로 납품합니다.** 답신의 결정
5건을 모두 반영했습니다.

생성 측에서 요청서 §5 의 1·2·3 단계를 먼저 돌렸고 **불일치 0건**입니다.

| 단계 | 결과 |
|---|---|
| 1. 형식 | 통과 — 필수 키·타입·단위·판정 어휘, run 하나당 파일 하나 |
| 2. HTML 대조 | 통과 — **448개 값 불일치 0건.** 재생성한 HTML 6개가 11-27 납품본과 바이트 동일 |
| 3. 내부 일관성 | 통과 — `samples[].well` ⊂ `cells[]`, 판정 재계산 일치, `overall_status` = 개별 판정 최악값, `Σ samples ≤ cells total` |

4단계(LIMS 대조)는 LIMS 쪽 작업입니다. **다만 그 단계가 계획대로 되지 않는
run 이 있습니다 — §3 을 먼저 읽어 주십시오.**

---

## 1. 납품물

| 파일 | run | 웰 |
|---|---|---|
| `qc_summary_r84285_20260108_080127.json` | 01-08 (사람 WGS) | 3 |
| `qc_summary_r84285_20260113_075724.json` | 01-13 (사람 WGS) | 5 |
| `qc_summary_r84285_20260219_052427.json` | 02-19 (마우스 TG 1차) | 4 |
| `qc_summary_r84285_20260326_071034.json` | 03-26 (마우스) | 4 |
| `qc_summary_r84285_20260402_061807.json` | 04-02 (마우스) | 4 |
| `qc_summary_r84285_20260408_043522.json` | 04-08 (마우스) | 4 |
| `qc_summary_r84285_20261124_025446.json` | 11-24 (마우스 TG 2차) | 4 |

`generator_commit` = `1087b2d`, `revision` = 1, `revision_note` = `null`.

**01월 두 run 의 HTML 은 합본 하나입니다** (`QC_Report_rawdata_r84285_20260108_
20260113.html`). 두 JSON 의 `meta.html_report` 가 같은 파일을 가리킵니다 —
답신 §2 의 요청대로 이것을 명시합니다. 2단계에서 두 JSON 을 같은 HTML 과
비교하십시오.

생성 명령은 `generate.sh` 로 함께 보냅니다. `--sample-map` 값은 11-27 리포트의
"샘플명 출처" 대조표에서 그대로 가져왔으므로, 같은 명령으로 같은 값이
재현됩니다.

---

## 2. 답신 결정 5건 — 반영 결과

| 결정 | 반영 |
|---|---|
| `run.status` 삭제 | 삭제 |
| `run.completed_at` 삭제 | 삭제 |
| `cells[].movie_length_min` 신설·필수 | `.sts.xml` 의 `MovieLength` 실측값. 01-08 은 1440.0, 나머지 6 run 은 1800.02 |
| `cells[].adaptive_loading` 삭제 | 삭제 |
| §3.2 추가 필드 전부 | 11개 전부 포함. 날짜는 `YYYY-MM-DD` 문자열 |
| `cells[].hifi_yield_total_gb`·`barcoded_pct` 필수 승격 | 포함. §4 의 범위 설명을 함께 읽어 주십시오 |
| `samples[]` 키 = `well` + `barcode` | 그렇게 구성. 지금은 cell 당 barcode 1개라 well 이 중복되지 않습니다 |
| `run.lims_import` / `samples[].lims_import` 선택 필드 | 포함. **28웰 전부 `null`** — metadata 의 값이 `DefaultUserDefinedFieldLIMS` 자리값입니다 |
| SMRT Link API | 논의하지 않음 |

### `control_template_kb`

28웰 전부 `11.0` 입니다 (`ControlKit@Description` 의 `"A fixed 11 kb DNA
template"`). 답신 §1-2 의 pass 수 검사용 참고값 —

```
control_rl_mean_kb / control_template_kb  =  실측 4.1 ~ 8.3 pass
```

이 범위를 3단계 검사에 쓰시면 11-27 에 있었던 단위 오류(subread 길이를
polymerase read length 로 착각 — 23~49 kb, pass 수 2.1~4.5)가 걸립니다.
정확한 허용 범위는 LIMS 쪽에서 정해서 알려 주시면 됩니다.

---

## 3. 〔중요〕 4단계 LIMS 대조 — `bio_sample_name` 이 9웰에서 쓸 수 없습니다

답신 §1-3 은 `samples[].bio_sample_name` 이 "LIMS Run Designer 가 CSV 의
`Bio Sample Name` 에 기록한 값" 이므로 이 필드만으로 4단계를 사람 이름이 아닌
LIMS 라벨로 맞출 수 있다고 하셨습니다.

**28웰 전수 확인 결과, `bio_sample_name` 이 `sample_name_metadata`
(장비 `WellSample Name`) 보다 많은 정보를 주는 run 은 11-24 하나뿐입니다.**

| run | 웰 | `bio_sample_name` | `WellSample Name` 과 | 4단계에 쓸 수 있나 |
|---|---|---|---|---|
| 20261124 | 4 | `2026-11-kyg-01` ~ `-04` | **다름** | **O** — 유일하게 독립된 LIMS 라벨 |
| 20260108 | 3 | `KTK9537`, `LNY9380`, `LDK6217` | 같음 | △ — 값은 LIMS 코드지만 `sample_name_metadata` 와 같은 문자열이라 **추가 정보가 없음** |
| 20260326 / 0402 / 0408 | 12 | `ctrl-1`, `exp1-1` … | 같음 | △ — 같은 이유 |
| 20260113 | 5 | `BioSample19` ~ `BioSample23` | 다름 | **X** — 자동 생성 자리값 |
| 20260219 | 4 | `BioSample24` ~ `BioSample27` | 다름 | **X** — 자동 생성 자리값 |

즉 `bio_sample_name` 은 **24웰에서 `sample_name_metadata` 의 사본이거나
자리값**입니다. 4단계를 이 필드 하나에 의존시키면 11-24 run 말고는 아무것도
대조되지 않습니다.

**하필 귀속 오류가 있었던 두 run 이 그 9웰입니다.** 20260113 은 11-27 에 정정한
사람 WGS 5웰이고, 20260219 는 `6238` → `TG-6283` 을 덮어쓴 마우스 TG run
입니다. 이 두 run 에서 `bio_sample_name` 으로 대조하면 아무것도 걸러지지
않습니다.

### 그래서 필드를 하나 추가했습니다 — 수용 여부를 알려 주십시오

```json
"bio_sample_name": "BioSample25",
"bio_sample_name_is_placeholder": true
```

`^BioSample\d+$` 에 맞으면 `true` 입니다. 4단계에서 `true` 인 웰은 이 필드로
대조하지 말고 경고로 남기시는 것을 권합니다. **답신에 없는 필드이므로 schema
1.0 확정 범위를 벗어납니다** — 빼야 한다면 다음 리비전에서 빼겠습니다.

`△` 15웰(`bio_sample_name` == `sample_name_metadata`)은 LIMS 쪽에서 두 값을
비교하면 바로 알 수 있으므로 별도 표시를 넣지 않았습니다.

### 당장 쓸 수 있는 대조 키

9웰에 대해서는 `sample_name_metadata`(장비 `WellSample Name`)와
`sample_name_diff` 를 쓰십시오. 20260219 의 `1_B01` 은 이렇게 나옵니다 —

```json
"sample_name": "TG-6283",
"sample_name_metadata": "6238",
"sample_name_source": "override",
"sample_name_diff": "different_sample"
```

`different_sample` 이면 표기 차이가 아니라 **다른 샘플을 가리키는 덮어쓰기**
입니다. 이 값이 4단계에서 가장 강한 신호입니다.

---

## 4. JSON 이 HTML 과 **일부러 다른** 곳 한 군데

2단계에서 걸릴 수 있으므로 미리 알립니다.

### `cells[].movie_time_hr` — 20260108 은 24, HTML 은 30

`movie_time_hr` 을 생성기 인자(`--movie-time`)가 아니라 **cell 마다
`.sts.xml` 의 `MovieLength` 에서 유도**하도록 바꿨습니다.

인자는 run 전체에 하나뿐이어서, 24 hr run 과 30 hr run 을 합친 리포트에서는
한쪽이 반드시 틀립니다. 01월 합본 리포트가 그 경우입니다 —

```
20260108   실측 1440.0 min = 24 hr     ← 리포트는 30 hr 로 선언
20260113   실측 1800.02 min = 30 hr
```

JSON 은 24 / 30 으로 각각 맞고, HTML 설명문은 두 run 모두 30 hr 이라고
적고 있습니다. **HTML 쪽이 틀렸습니다.** `movie_time_hr` 은 판정에 쓰이지
않는 표시값이라 다른 수치에는 영향이 없습니다.

HTML 을 고쳐서 다시 납품할지는 알려 주십시오. 합본 리포트에서 run 별로 다른
값을 표시하는 변경이라 HTML 레이아웃을 건드립니다 — LIMS import 가 11-27 처럼
깨질 수 있으니 **JSON 으로 넘어가신 뒤에 하는 쪽**을 권합니다.

### 그 외는 전부 동일

재생성한 HTML 6개가 11-27 납품본과 **바이트 동일**합니다(생성 시각 줄 제외).
JSON 추가가 HTML 을 바꾸지 않았습니다.

HTML 이 표시하는 지표는 **HTML 과 같은 소수 자리**로 냈습니다. 자리수가
다르면 값이 같아도 반올림 경계에서 깨집니다 — 처음에 P1 을 2자리로 냈다가
`77.55` vs HTML `77.6` 같은 불일치가 6건 났고, 1자리로 맞춰 해소했습니다.
HTML 에 없는 필드(`zmw_p0_pct` 등)만 더 정밀합니다. 그래서
`zmw_p0 + p1 + p2` 의 합은 반올림 때문에 100.00 에서 최대 0.05 벗어납니다.

---

## 5. cell 범위와 sample 범위 — 지금은 같은 값이고, 그것이 맞습니다

`cells[].hifi_yield_total_gb` 와 `samples[].hifi_yield_gb` 는 **같은 값**입니다.
`ccs_report.json` 이 이미 **cell 전체** 범위이고 cell 당 barcode 가 1개이기
때문입니다. barcode 미할당 몫은 `barcoded_pct` 가 담습니다 —

```
run 별 barcoded_pct (28웰)
  20261124   99.73 ~ 99.86     미할당 0.14 ~ 0.27 %
  20260108   99.45 ~ 99.74     미할당 0.26 ~ 0.55 %
  20260113   99.15 ~ 99.76     미할당 0.24 ~ 0.85 %
  20260402   99.17 ~ 99.62     미할당 0.38 ~ 0.83 %
  20260408   98.87 ~ 99.66     미할당 0.34 ~ 1.13 %
  20260326   98.72 ~ 99.48     미할당 0.52 ~ 1.28 %
  20260219   98.56 ~ 99.59     미할당 0.41 ~ 1.44 %   ← 최대
```

### HiFi Yield 판정은 cell 값으로 하는 것이 맞습니다

제조사 기준은 **`100–120 Gb / SMRT Cell`** 입니다 (103-604-700, 15–20 kb 행).
장비·시약의 성능 스펙이므로 **cell 전체 수율과 비교하는 것이 맞습니다.**
barcode 할당 뒤의 샘플 몫과 비교할 값이 아닙니다.

이것을 명확히 해 두는 이유는, 샘플 몫으로 보정하면 100 Gb 경계에 있는 3웰의
판정이 바뀌기 때문입니다 —

| run / well | 샘플 | cell 수율 | 샘플 몫 | 현재 판정 | 보정 시 |
|---|---|---|---|---|---|
| 20260113 / 2_A01 | 16_BYUN_HY | 100.1 | 99.2 | PASS | WARNING |
| 20260219 / 1_B01 | TG-6283 | 100.3 | 98.9 | PASS | WARNING |
| 20260326 / 1_D01 | Exp3-1 | 100.1 | 99.6 | PASS | WARNING |

**이 3건은 바꾸지 않습니다.** 기준이 cell 단위이므로 현재 PASS 가 맞습니다.
LIMS 쪽에서 이 3샘플을 재검토하실 필요는 없습니다. 경계에 있다는 사실만
알고 계시면 됩니다.

### Est. Coverage 는 샘플 몫으로 계산해야 맞고, 지금은 약간 낙관적입니다

coverage 는 **샘플에 돌아간 염기**를 유전체 크기로 나눈 값이라 barcode 할당
뒤의 값으로 계산하는 것이 맞습니다. 현재는 cell 값을 쓰므로
**0.14 ~ 1.44 % 과대평가**입니다.

**28웰 전부에서 판정은 바뀌지 않습니다** (보정 전후 PASS/WARNING/FAIL 동일,
변동 0건). 내부 기준(35× / 25×)과의 거리가 이 오차보다 훨씬 크기 때문입니다.

고칠지 알려 주십시오. 고치면 `samples[].coverage_x` 가 11-27 HTML 과
달라지므로 **2단계가 반려**됩니다 — HTML 을 같이 고쳐 `revision` 2 로 다시
납품하는 것이 맞습니다. 판정이 하나도 바뀌지 않는 0.1~1.4% 보정을 위해
두 산출물을 다시 내는 것이 타당한지는 LIMS 쪽 판단에 맡기겠습니다.

### multiplex 가 시작되면 구조가 달라집니다

- `cells[].hifi_yield_total_gb` — cell 전체. **HiFi Yield 판정은 계속 여기서**
  합니다 (기준이 cell 단위이므로).
- `samples[].hifi_yield_gb` — barcode 별 염기 수를 따로 세야 합니다
  (`.pbi` 를 읽어야 하므로 생성기 변경이 필요합니다). 그때는 `coverage_x` 도
  자동으로 이 값에서 나옵니다.

한 cell 에 여러 barcode 를 넣는 run 이 정해지면 **그 run 전에** 알려 주십시오.

## 6. 재생성 규약

같은 run 을 다시 만들면 같은 파일명으로 덮고 `meta.revision` 을 올립니다.
생성기가 강제합니다 —

```
--revision 2 --revision-note "<이유>"      # note 없이 revision>1 이면 종료
```

`revision` 이 올라가는 경우는 두 가지입니다. ① 생성기의 측정·판정이 바뀐 때
(11-27 같은 경우), ② 같은 데이터에서 schema 가 바뀐 때. 어느 쪽인지는
`revision_note` 와 `generator_commit` 으로 구분하십시오.

---

## 7. 확인 부탁드리는 것

1. §3 `bio_sample_name_is_placeholder` 수용 여부 (schema 1.0 밖의 추가입니다)
2. §4 HTML 의 20260108 movie time(30 → 24) 을 고쳐 다시 납품할지, JSON 전환
   후로 미룰지
3. §2 `control_rl_mean_kb / control_template_kb` 의 허용 pass 수 범위
4. §5 `coverage_x` 를 샘플 몫으로 보정할지 (판정은 28웰 전부 그대로이고,
   보정하면 HTML 도 같이 고쳐 `revision` 2 로 다시 내야 합니다)
5. §5 multiplex run 계획이 정해지면 그 run 전에 통보
6. 1~3단계는 생성 측에서 통과했으니, 4단계 결과만 회신해 주시면 됩니다
