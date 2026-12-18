#!/usr/bin/env python3
"""figrism 번들 폴더가 계약에 맞는지 검사한다 — 어느 파이프라인이든 번들을 낸 뒤 마지막에 돌린다.

    python3 validate_figrism_bundles.py <번들 | 번들을 담은 폴더> [...] [--figrism /path/to/bin/figrism]

번들 = `inputs/data.csv` + `metadata/metadata.yaml` 을 가진 폴더. 폴더를 주면 그 아래에서
번들을 전부 찾는다.

**무엇을 보나** (근거: figrism 0.5.3 계약 문서와 2026-12-18 figrism 쪽 회신)
  구조      inputs/data.csv, metadata/metadata.yaml 이 있다                        (오류)
  인코딩    UTF-8, BOM 없음                                                          (오류)
            LF 줄끝 (CRLF 는 "LF 권장")                                              (경고)
  결측      `NA` 같은 문자열 토큰이 없다 — 결측은 "행을 뺀다"가 계약 원칙이고
            문자열 `NA` 는 계약 열에 따라 처리가 달라질 수 있다                       (경고)
  metadata  plot_type 이 있다. plot_params 가 있으면 매핑이다                         (오류)
            plot_params 가 가리키는 열(`*_col`)이 data.csv 에 있다                    (오류)
            좌표 열이 있으면 coordinate_system 이 적혀 있다 — 좌표 규칙은 metadata 에 적는다 (경고)
  figrism   `--figrism` 을 주면 `figrism bundle check` 도 돌린다 (plot_type 계약·렌더러 확인).
            "계약/renderer 가 없다"(figrism 은 info)는 그릴 수 없다는 뜻이라 경고로 올린다   (경고)

**왜 `NA` 를 오류가 아니라 경고로 두나.** 회신은 "피하는 것이 좋다"이고 금지가 아니다. 다만
납품 번들에는 아직 `NA` 가 많아서(TG r2.10 은 전체 셀의 상당수) 오류로 두면 모든 번들이 막힌다.
경고로 개수를 센다. 새 번들은 0 이어야 한다.

종료 코드: 0 = 오류 없음, 1 = 오류 있음, 2 = 검사가 성립하지 않음(번들이 없거나 --figrism 검사가 돌지 못함).
"""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

try:
    import yaml
except ImportError:  # pragma: no cover
    sys.exit("pyyaml 이 필요하다 (wgs-tertiary-pipeline env 에 있다)")

NA_TOKENS = {"NA", "N/A", "NaN", "nan", "NULL", "null", "None"}
COORD_COLS = {"start", "end", "pos", "position", "chrom", "chr", "host_pos", "partner_pos", "start_bp", "end_bp"}
SAMPLE_ROWS = 200_000  # 큰 표(40만 행)는 앞쪽만 센다 — 토큰은 보통 처음부터 나온다


def find_bundles(paths):
    found = []
    for p in paths:
        p = os.path.abspath(p)
        if os.path.exists(os.path.join(p, "metadata", "metadata.yaml")) or os.path.isdir(os.path.join(p, "inputs")):
            found.append(p)
            continue
        for root, dirs, _files in os.walk(p):
            if "metadata" in dirs and "inputs" in dirs:
                found.append(root)
                dirs[:] = []  # 번들 안은 더 내려가지 않는다
    return sorted(set(found))


def check_bundle(path):
    """(findings, info). finding = (level, check, message)."""
    f = []
    info = {"bundle": path, "plot_type": None, "rows": None}
    data = os.path.join(path, "inputs", "data.csv")
    meta = os.path.join(path, "metadata", "metadata.yaml")

    if not os.path.isfile(data):
        f.append(("error", "structure", "inputs/data.csv 가 없다"))
    if not os.path.isfile(meta):
        f.append(("error", "structure", "metadata/metadata.yaml 이 없다"))

    header = []
    if os.path.isfile(data):
        raw = open(data, "rb").read(1_000_000)
        if raw.startswith(b"\xef\xbb\xbf"):
            f.append(("error", "encoding", "UTF-8 BOM 이 있다"))
        try:
            raw.decode("utf-8")
        except UnicodeDecodeError as e:
            f.append(("error", "encoding", f"UTF-8 이 아니다 ({e.reason})"))
        if b"\r\n" in raw:
            f.append(("warn", "encoding", "CRLF 줄끝 (figrism 은 LF 권장)"))

        tokens = {}
        n = 0
        with open(data, newline="", encoding="utf-8", errors="replace") as fh:
            reader = csv.reader(fh)
            header = next(reader, [])
            for row in reader:
                n += 1
                if n <= SAMPLE_ROWS:
                    for i, v in enumerate(row):
                        if v.strip() in NA_TOKENS and i < len(header):
                            tokens[header[i]] = tokens.get(header[i], 0) + 1
        info["rows"] = n
        if n == 0:
            f.append(("error", "structure", "data.csv 에 행이 없다"))
        if tokens:
            total = sum(tokens.values())
            top = ", ".join(f"{k}({v})" for k, v in sorted(tokens.items(), key=lambda kv: -kv[1])[:4])
            f.append(("warn", "missing", f"결측을 문자열 토큰으로 표기한 셀 {total}개 — {top}"))

    md = {}
    if os.path.isfile(meta):
        try:
            md = yaml.safe_load(open(meta, encoding="utf-8")) or {}
        except yaml.YAMLError as e:
            f.append(("error", "metadata", f"metadata.yaml 을 읽을 수 없다: {e}"))
            md = {}
        if not isinstance(md, dict):
            f.append(("error", "metadata", "metadata.yaml 최상위가 매핑이 아니다"))
            md = {}
        info["plot_type"] = md.get("plot_type")
        if not md.get("plot_type"):
            f.append(("error", "metadata", "plot_type 이 없다 — 어떤 그림으로 그릴지 번들이 말해야 한다"))
        pp = md.get("plot_params")
        if pp is not None and not isinstance(pp, dict):
            f.append(("error", "metadata", "plot_params 가 매핑이 아니다"))
        elif isinstance(pp, dict) and header:
            for k, v in pp.items():
                if k.endswith("_col") and isinstance(v, str) and v not in header:
                    f.append(("error", "metadata", f"plot_params.{k}={v!r} 가 data.csv 열에 없다"))
        # 좌표 열이 있는 번들에서만 요구한다 — PCA·표 같은 번들에까지 붙이면 소음이다
        coord_cols = COORD_COLS & {h.strip().lower() for h in header}
        if coord_cols and not md.get("coordinate_system"):
            f.append(("warn", "metadata",
                      f"좌표 열({', '.join(sorted(coord_cols))})이 있는데 coordinate_system 이 없다 "
                      "(좌표 규칙은 metadata 에 적는다)"))
    return f, info


def figrism_check(bundles, figrism_bin):
    """`figrism bundle check <번들 경로들> --json` 을 임시 figrism 프로젝트에서 돌린다.

    번들 경로를 **직접** 넘긴다. 번들을 심볼릭 링크로 raw_data/ 아래에 두는 방식은 figrism 이
    "no bundles found" 라고 하며 아무것도 읽지 않는다(실측) — 한 번 그 방식으로 짰다가 검사가
    조용히 건너뛰어졌다. 돌지 못했거나 번들을 하나도 읽지 못하면 (None, 이유) 를 돌려준다.
    """
    tmp = tempfile.mkdtemp(prefix="figrism_validate_")
    try:
        r0 = subprocess.run([figrism_bin, "init", tmp], capture_output=True, text=True)
        if r0.returncode != 0:
            return None, f"figrism init 실패: {(r0.stderr or r0.stdout)[:300]}"
        r = subprocess.run([figrism_bin, "bundle", "check", *bundles, "--json"], cwd=tmp,
                           capture_output=True, text=True)
        try:
            items = json.loads(r.stdout)
        except json.JSONDecodeError:
            return None, (r.stderr or r.stdout or "출력 없음")[:300]
        out = {}
        for it in items:
            fs = []
            for x in it["findings"]:
                lvl, msg = x["level"], x["message"]
                # figrism 은 "계약·renderer 가 없다" 를 info 로 낸다. 그런데 그것은 **그림을 그릴 수
                # 없다**는 뜻이다. 그냥 통과로 두면 그릴 수 없는 번들이 검증을 통과한다. 그쪽 저장소의
                # 사용자 정의 renderer 일 수 있어 오류로 막지는 않고 경고로 올린다.
                if lvl == "info" and msg.startswith(("no contract for", "no renderer registered")):
                    lvl = "warn"
                    msg += " — 설치된 figrism 에 없다 (그림 쪽 사용자 정의 renderer 이면 무시)"
                fs.append((lvl, "figrism", msg))
            out[os.path.abspath(it["bundle"])] = fs
        missing = [b for b in bundles if b not in out]
        if missing:
            return None, f"figrism 이 번들 {len(missing)}개를 읽지 못했다 (예: {missing[0]})"
        return out, ""
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--figrism", help="figrism 실행 파일 경로 (주면 bundle check 도 돌린다)")
    ap.add_argument("-v", "--verbose", action="store_true", help="통과한 번들도 보여 준다")
    args = ap.parse_args(argv)

    bundles = find_bundles(args.paths)
    if not bundles:
        print("검사할 번들이 없다 — 검사가 성립하지 않는다", file=sys.stderr)
        return 2

    extra = {}
    if args.figrism:
        extra, why = figrism_check(bundles, args.figrism)
        if extra is None:
            # --figrism 을 줬다는 것은 그 검사를 믿겠다는 뜻이다. 조용히 건너뛰면 "통과" 가 거짓이 된다.
            print(f"❌ --figrism 검사가 돌지 못했다: {why}", file=sys.stderr)
            return 2

    n_err = n_warn = 0
    print(f"번들 {len(bundles)}개 검사\n")
    for b in bundles:
        findings, info = check_bundle(b)
        findings += extra.get(b, [])
        e = sum(1 for x in findings if x[0] == "error")
        w = sum(1 for x in findings if x[0] in ("warn", "warning"))
        n_err += e
        n_warn += w
        if findings or args.verbose:
            mark = "❌" if e else ("⚠️ " if w else "✅")
            print(f"{mark} {b}  [{info['plot_type']}, {info['rows']}행]")
            for lvl, chk, msg in findings:
                print(f"     {lvl:5s} {chk:9s} {msg}")
    print(f"\n오류 {n_err}건 · 경고 {n_warn}건 · 번들 {len(bundles)}개")
    return 1 if n_err else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
