#!/usr/bin/env python3
"""설계 binder 의 접촉면이 PD-1 이 쓰는 면과 얼마나 겹치는가.

왜 이것을 보는가
----------------
차단은 친화도만으로 성립하지 않습니다. 설계한 binder 가 **PD-1 이 실제로
쓰는 자리**에 앉아야 경쟁이 일어나고, 다른 자리에 앉으면 아무리 세게 붙어도
PD-1 결합을 막지 못합니다.

H2 는 지정한 **핫스팟 4개**의 접촉 여부만 셉니다. 그 4개는 PD-1 계면
18잔기 중 일부이므로, H2 가 통과해도 계면 전체와 얼마나 겹치는지는
알 수 없습니다. 이 스크립트가 그 빈칸을 메웁니다.

무엇을 재는가
------------
PD-1 계면 = `inputs/hotspots.json` 의 `epitope_all` (4ZQK 에서 PD-1 사슬 B 와
4.5 Å 이내 접촉하는 PD-L1 잔기 18개).

설계마다 세 수치를 냅니다.

| 지표 | 정의 | 묻는 것 |
|---|---|---|
| **recall** | (binder 접촉 ∩ PD-1 계면) / PD-1 계면 | PD-1 이 쓰는 자리를 얼마나 덮는가 |
| **precision** | (binder 접촉 ∩ PD-1 계면) / binder 접촉 | binder 의 접촉이 계면에 집중되는가 |
| **Jaccard** | 교집합 / 합집합 | 두 면이 얼마나 같은가 |

recall 이 낮으면 계면의 일부만 가리므로 차단이 불완전할 수 있고,
precision 이 낮으면 계면 밖까지 넓게 붙어 선택성이 떨어질 수 있습니다.
둘은 상충할 수 있어 함께 봅니다.

한계
----
- **기하학적 중첩일 뿐 경쟁 결합의 측정이 아닙니다.** 실제 차단은
  competitive ELISA·SPR 로 재야 합니다.
- RFdiffusion 출력에는 사이드체인이 없어 기본 모드는 CA–CA 8 Å 입니다
  (H2a 와 같은 기준). 사이드체인이 있는 구조에는 중원자 4.5 Å 을 씁니다.
- PD-1 계면 정의 자체가 단일 결정 구조(4ZQK)에서 나왔습니다.

사용
----
    python scripts/epitope_overlap.py --out epitope_overlap.csv
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h2_hotspot_contacts import read_pdb, target_numbering, contacts, MODES


def analyse(path: str, epitope: set[int], target_chain: str | None, mode: str | None):
    chains, has_sc = read_pdb(path, ca_only=False)
    if mode is None:
        mode = "heavy4.5" if has_sc else "ca8"
    cfg = MODES[mode]
    chains, _ = read_pdb(path, ca_only=cfg["ca_only"])

    # 타깃은 잔기 수가 많은 쪽입니다 (PD-L1 115잔기, binder 70-100).
    # h2_hotspot_contacts.py 와 같은 규칙을 씁니다. 사슬 문자로 고정하면
    # 출력마다 A/B 가 뒤바뀌어 조용히 binder 를 타깃으로 세게 됩니다.
    if target_chain is None:
        target_chain = max(chains, key=lambda c: len(chains[c]))
    if target_chain not in chains:
        return None
    tgt = chains[target_chain]
    binder_ids = [c for c in chains if c != target_chain]
    if not binder_ids:
        return None
    binder = [xyz for b in binder_ids for v in chains[b].values() for xyz in v]

    num, src = target_numbering(path, target_chain, list(tgt), first=18)
    tgt_orig = {num.get(k, k): v for k, v in tgt.items()}

    hit = contacts(binder, tgt_orig, cfg["cutoff"])
    inter = hit & epitope
    recall = len(inter) / len(epitope) if epitope else 0.0
    prec = len(inter) / len(hit) if hit else 0.0
    union = hit | epitope
    jac = len(inter) / len(union) if union else 0.0
    return dict(
        name=os.path.splitext(os.path.basename(path))[0],
        mode=mode, numbering_source=src,
        n_contact=len(hit), n_overlap=len(inter),
        recall=round(recall, 3), precision=round(prec, 3), jaccard=round(jac, 3),
        contacts=" ".join(str(x) for x in sorted(hit)),
        missed_epitope=" ".join(str(x) for x in sorted(epitope - hit)),
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hotspots", default="inputs/hotspots.json")
    ap.add_argument("--glob", nargs="*", default=["outputs/pdl1_*.pdb"])
    ap.add_argument("--target-chain", default=None,
                    help="기본값은 잔기 수가 많은 사슬 자동 선택")
    ap.add_argument("--mode", choices=list(MODES), default=None,
                    help="기본값은 사이드체인 유무로 자동 선택")
    ap.add_argument("--out", default="epitope_overlap.csv")
    a = ap.parse_args(argv)

    hs = json.loads(Path(a.hotspots).read_text())
    epitope = set(hs["epitope_all"])
    print(f"PD-1 계면 {len(epitope)}잔기: {sorted(epitope)}")

    paths = sorted(p for g in a.glob for p in glob.glob(g))
    print(f"구조 {len(paths)}건\n")

    rows = []
    for p in paths:
        r = analyse(p, epitope, a.target_chain, a.mode)
        if r:
            r["group"] = "epitope" if "_epi" in r["name"] else "control"
            rows.append(r)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    by = {}
    for r in rows:
        by.setdefault(r["group"], []).append(r)
    print(f"{'군':10s}{'n':>4s}{'recall':>10s}{'precision':>12s}{'jaccard':>10s}{'접촉수':>8s}")
    for k in ("epitope", "control"):
        v = by.get(k)
        if not v:
            continue
        print(f"{k:10s}{len(v):4d}"
              f"{st.median([x['recall'] for x in v]):10.3f}"
              f"{st.median([x['precision'] for x in v]):12.3f}"
              f"{st.median([x['jaccard'] for x in v]):10.3f}"
              f"{st.median([x['n_contact'] for x in v]):8.1f}")

    # PD-1 계면 잔기별로 몇 건이 덮었는가
    print(f"\nPD-1 계면 잔기별 피복률 (설계군 n={len(by.get('epitope', []))})")
    epi = by.get("epitope", [])
    cov = {r: sum(1 for x in epi if str(r) in x["contacts"].split()) for r in sorted(epitope)}
    desig = {int(x.lstrip("A")) for x in hs["hotspots_epitope"]}
    for r, c in cov.items():
        bar = "#" * int(20 * c / max(1, len(epi)))
        star = " ★지정" if r in desig else ""
        print(f"  A{r:<4d} {c:3d}/{len(epi)} {bar}{star}")
    print(f"\n-> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
