# 납품 — 20261124 QC JSON `revision` 3 (CaMKII-Cre) + 2차 분석 QC 리포트

**수신: LIMS (`ibs-CMG-NGS/ngs-sample-qc-lims`)**
**발신: `hifi-human-wgs-wdl-custom`**
**작성: 2026-12-09 · 대상: `VALIDATION_qc_summary_json_r2_2026-12-02.md` §1**

---

## 0. 결론

회신 §1 에서 요청하신 대로 **20261124 run 의 QC JSON 을 `revision` 3** 으로,
**2차 분석 산출물(QC 리포트)과 함께** 보냅니다. 2차 분석은 2026-12-09 02:58 에
네 샘플 모두 끝났습니다(실패 0건).

| 파일 | 내용 |
|---|---|
| `qc_summary_r84285_20261124_025446.json` | revision 3, `generator_commit` `adba97e` |
| `QC_Report_rawdata_r84285_20261124.html` | 같은 실행의 원시 QC HTML |
| `QC_Report_secondary_2026-kyg-mouse-tg-2_2026-12-09.html` | 2차 분석 QC 리포트, 4샘플 |

---

## 1. revision 3 — revision 2 와의 차이 (기계 비교, 전부)

```
meta.revision                  2           → 3
meta.revision_note             (필드명 정정) → sample_name camk-cre → CaMKII-Cre (LIMS 등록명, 2026-12-02 회신)
meta.generator_commit          4ce8ac1     → adba97e
samples[1_B01].sample_name          camk-cre  → CaMKII-Cre
samples[1_B01].sample_name_source   metadata  → override
samples[1_B01].sample_name_diff     null      → notation
```

`cells[]`·`run` 은 동일합니다. 수치·판정은 하나도 바뀌지 않았습니다.

**`sample_name_diff` 를 `notation` 으로 냈습니다 — `different_sample` 이 아닙니다.**
`camk-cre` 와 `CaMKII-Cre` 는 표기 규칙(대소문자·구분자)만으로는 같아지지
않아서, 그대로 두면 생성기가 `different_sample` 로 분류합니다. 그 값을 4단계의
가장 강한 신호로 쓰신다고 했으므로, 확인된 개명에 붙이면 허위 경보가 됩니다.
**LIMS 가 정한 등록명으로의 개명은 `--sample-rename` 으로 따로 선언**하고
`notation` 으로 냅니다. 확인되지 않은 덮어쓰기(`--sample-map`)는 지금처럼
`different_sample` 로 나갑니다.

같은 실행의 HTML 도 대조표 '차이' 열에 **"등록명 (확인됨)"** 으로 적습니다.

`bio_sample_name` 은 말씀대로 장비 값(`2026-11-kyg-02`) 그대로입니다.

---

## 2. 2차 분석 QC 리포트

```
              커버리지   small variants   SV        원시 QC 추정 커버리지
pv-cre         35.8×        172,645      10,442        36.5×
CaMKII-Cre     28.1×        180,023      10,233        28.7×
aldh1l1-egfp   34.7×        181,825      10,641        35.5×
hba-floxed     43.9×      2,213,715      36,317        44.9×
```

커버리지가 네 샘플 모두 원시 QC 추정과 2% 안에서 맞습니다.

리포트의 표시 이름은 등록명입니다. 다만 **산출물 파일 목록에는 실제 파일명
`camk-cre.*` 가 그대로** 나옵니다 — 2차 산출물은 run metadata 이름으로 생성된
그대로 두기로 했고(개명하지 않음), 리포트에서 이름을 바꾸면 존재하지 않는
파일을 가리키게 됩니다.

### hba-floxed 의 변이 수는 QC 실패가 아닙니다

다른 세 샘플의 약 12배입니다. 리포트만 보면 이상치로 보일 수 있어 측정한
성격을 적습니다.

| 지표 | pv-cre | hba-floxed | 해석 |
|---|---|---|---|
| SNV 비율 | 55.2% | **79.6%** | 노이즈는 indel 쪽으로 치우친다 |
| 이형접합 ALT 비율 중앙값 | 0.44 | **0.49** | 오염이면 0.1–0.3 에 몰린다 |
| ALT 비율 < 0.30 인 이형접합 | 17.3% | **3.9%** | 〃 |
| 동형 대체(hom-alt) | 61,195 | **718,612** | 오염으로는 생기지 않는다 |

변이가 **특정 염색체 구간에 몰려 있습니다** — chr11 30–55 Mb·chr14 0–95 Mb 는
동형으로, chr11 55–120 Mb·chr19 0–45 Mb 는 이형으로 B6 참조와 다르고, chr2 등
나머지는 다른 샘플과 같은 수준입니다. **B6 가 아닌 계통의 큰 분절을 가진
유전 배경**으로 보이며, 시퀀싱·분석 품질 문제가 아닙니다. 계통 판정은 하지
않았습니다.

---

## 3. 다음

- 이 run 부터 등록명은 **분석 전에** 정합니다. `well_inputs.py --sample-rename`
  이 생겨, 다음 배치는 출력 파일·BAM `SM`·VCF 샘플 열까지 등록명으로 나옵니다.
- 새 run 은 계속 HTML 과 JSON 을 같은 실행에서 함께 냅니다.
