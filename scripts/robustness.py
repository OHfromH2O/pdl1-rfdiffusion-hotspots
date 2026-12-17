#!/usr/bin/env python3
"""판정 기준의 민감도와 통계적 유의성을 사후에 확인합니다.

왜 이걸 재는가
--------------
두 가지 질문에 답하기 위해서입니다.

1. **"왜 하필 그 컷오프인가?"** — 4.5 Å 과 8 Å 은 관례값이고, 사전 등록으로
   사후 조정을 막아 두었지만 그것만으로는 "그 값에서만 나오는 결과"가 아님을
   보이지 못합니다. CA–CA 컷오프를 6–12 Å 으로 쓸어 결론이 뒤집히는지 봅니다.
   (중원자 4.5 Å 쪽은 AF2 복합체가 2건만 커밋되어 있어 같은 스윕이 불가능합니다.
   `outputs/README.md` 참조.)

2. **"n=50 인데 통계 검정은?"** — 사전 등록은 비율 비교만 요구했고 통계 검정을
   명시하지 않았습니다. 이분형 결과에는 Fisher 정확검정이 맞으므로 사후에
   덧붙입니다. **사후 추가임을 명시합니다** — 판정을 바꾸지 않으며, 이미 나온
   결론에 불확실성 수치를 붙이는 용도입니다.

출력은 커밋된 CSV 와 백본 100건만 씁니다. GPU·네트워크 불필요.
"""
from __future__ import annotations

import argparse
import collections
import csv
import glob
import os
import sys
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h2_hotspot_contacts import read_pdb, target_numbering, contacts  # noqa: E402

HOTSPOTS = {"epi": [56, 115, 121, 123], "ctrl": [32, 106, 109, 132]}
# 백본 파일명이 두 묶음으로 나뉘어 있습니다 (pdl1_epi_* 25건 + pdl1_epi2_* 25건).
# 한쪽만 잡으면 군 크기가 어긋나므로 둘 다 명시합니다.
PATTERNS = {
    "epi": ["outputs/pdl1_epi_*.pdb", "outputs/pdl1_epi2_*.pdb"],
    "ctrl": ["outputs/pdl1_ctrl_*.pdb", "outputs/pdl1_ctrl2_*.pdb"],
}
SWEEP = [6.0, 7.0, 8.0, 9.0, 10.0, 12.0]
REGISTERED_CA = 8.0
MIN_HITS = 2  # 사전 등록: 핫스팟 4개 중 2개 이상


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """2x2 분할표 [[a,b],[c,d]] 의 양측 Fisher 정확검정 p값."""
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c
    def prob(x: int) -> float:
        return comb(r1, x) * comb(r2, c1 - x) / comb(n, c1)
    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(sum(prob(x) for x in range(lo, hi + 1)
                   if prob(x) <= p_obs * (1 + 1e-9)), 1.0)


def load_backbones() -> dict:
    """군별로 (binder 원자, 핫스팟 잔기) 쌍을 미리 만들어 둡니다."""
    cache: dict[str, list] = {}
    for grp, pats in PATTERNS.items():
        files = sorted(f for p in pats for f in glob.glob(p))
        if not files:
            raise SystemExit(f"[중단] {grp} 백본을 찾지 못했습니다: {pats}")
        for path in files:
            chains, _ = read_pdb(path, True)
            # 타깃은 잔기 수가 많은 쪽입니다 (PD-L1 115잔기, binder 70-100).
            tgt_chain = max(chains, key=lambda c: len(chains[c]))
            num, _src = target_numbering(path, tgt_chain, list(chains[tgt_chain].keys()))
            renum = {num.get(r, r): v for r, v in chains[tgt_chain].items()}
            binder = [a for c in chains if c != tgt_chain
                      for v in chains[c].values() for a in v]
            cache.setdefault(grp, []).append(
                (binder, {k: v for k, v in renum.items() if k in HOTSPOTS[grp]}))
    return cache


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="robustness.csv")
    a = ap.parse_args()
    rows = []

    print("[1] H2a 기준(CA–CA) 컷오프 민감도 — 핫스팟 4개 중 2개 이상 접촉\n")
    cache = load_backbones()
    print(f"    {'컷오프':>8}{'설계군':>12}{'대조군':>12}{'비율':>9}{'Fisher p':>12}   판정")
    for cut in SWEEP:
        n = {g: len(cache[g]) for g in cache}
        hit = {g: sum(1 for b, t in cache[g] if len(contacts(b, t, cut)) >= MIN_HITS)
               for g in cache}
        pe, pk = hit["epi"] / n["epi"], hit["ctrl"] / n["ctrl"]
        ratio = pe / pk if pk else float("inf")
        p = fisher_exact_two_sided(hit["epi"], n["epi"] - hit["epi"],
                                   hit["ctrl"], n["ctrl"] - hit["ctrl"])
        mark = "  <- 사전 등록값" if cut == REGISTERED_CA else ""
        print(f"    {cut:7.1f}Å{hit['epi']:>7}/{n['epi']:<4}{hit['ctrl']:>7}/{n['ctrl']:<4}"
              f"{ratio:8.2f}x{p:12.3g}   {'통과' if ratio >= 2 else '불통과'}{mark}")
        rows.append(dict(test="h2a_cutoff_sweep", param=f"ca{cut}",
                         design=f"{hit['epi']}/{n['epi']}", control=f"{hit['ctrl']}/{n['ctrl']}",
                         ratio=round(ratio, 3) if ratio != float("inf") else "inf",
                         fisher_p=f"{p:.3g}"))

    print("\n[2] 사후 Fisher 정확검정 — 사전 등록은 비율 비교만 요구했습니다\n")
    checks = []
    if os.path.isfile("h2_af2_heavy.csv"):
        r = list(csv.DictReader(open("h2_af2_heavy.csv", encoding="utf-8")))
        f = lambda x: x["success"].strip().lower() in ("true", "1", "yes", "통과")
        checks.append(("H2b 중원자 4.5 Å (사전 등록 기준)", r, f))
    if os.path.isfile("h2_contacts.csv"):
        r = list(csv.DictReader(open("h2_contacts.csv", encoding="utf-8")))
        f = lambda x: x["success"].strip().lower() in ("true", "1", "yes", "통과")
        checks.append(("H2a CA–CA 8.0 Å (사전 등록 기준)", r, f))
    if os.path.isfile("epitope_overlap.csv"):
        r = list(csv.DictReader(open("epitope_overlap.csv", encoding="utf-8")))
        checks.append(("PD-1 계면 1잔기 이상 접촉 (사후)", r, lambda x: float(x["recall"]) > 0))
    if os.path.isfile("h1_joined.csv"):
        r = list(csv.DictReader(open("h1_joined.csv", encoding="utf-8")))
        def sasa(x):
            try: return float(x["sasa"]) > 500
            except (ValueError, KeyError): return False
        def dg(x):
            try: return float(x["dG"]) < -10
            except (ValueError, KeyError): return False
        checks += [("계면 형성 dSASA_int > 500 Å² (사후)", r, sasa),
                   ("dG_separated < −10 REU (사후)", r, dg)]

    for label, data, pred in checks:
        cnt = collections.defaultdict(lambda: [0, 0])
        for x in data:
            k = 0 if "epi" in x["name"] else 1
            cnt["n"][k] += 1
            if pred(x):
                cnt["hit"][k] += 1
        a_, c_ = cnt["hit"]; na, nc = cnt["n"]
        if not (na and nc):
            continue
        p = fisher_exact_two_sided(a_, na - a_, c_, nc - c_)
        verdict = "유의" if p < 0.05 else "**차이 없음**"
        print(f"    {label}")
        print(f"      설계군 {a_}/{na} ({100*a_/na:.0f}%)  대조군 {c_}/{nc} ({100*c_/nc:.0f}%)"
              f"   Fisher 양측 p = {p:.3g}  -> {verdict}")
        rows.append(dict(test="fisher_exact", param=label,
                         design=f"{a_}/{na}", control=f"{c_}/{nc}",
                         ratio=round((a_/na)/(c_/nc), 3) if c_ else "inf",
                         fisher_p=f"{p:.3g}"))

    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"\n-> {a.out}")
    print("\n주의: Fisher 검정은 사후 추가입니다. 사전 등록된 판정(비율 2배)을")
    print("바꾸지 않으며, 이미 나온 결론에 불확실성 수치를 붙이는 용도입니다.")


if __name__ == "__main__":
    main()
