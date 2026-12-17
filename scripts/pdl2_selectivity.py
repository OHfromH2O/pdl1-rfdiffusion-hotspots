#!/usr/bin/env python3
"""PD-L1 에피토프 잔기 중 어디가 PD-L2와 다른가 — 선택성 결정 위치.

왜 이것을 보는가
----------------
설계한 binder 가 PD-L1 에 붙는다는 것만으로는 부족합니다. PD-L2(PDCD1LG2)도
같은 수용체 PD-1 에 결합하는 B7 계열 리간드이고, 두 리간드의 IgV 도메인은
서열이 상당히 겹칩니다. 따라서 PD-L1 에피토프 안에서 **PD-L2 와 같은 잔기**를
주로 접촉하는 binder 는 PD-L2 에도 붙을 가능성이 있고, 그것은 off-target 입니다.

반대로 **PD-L2 와 다른 잔기**가 선택성을 만드는 자리입니다. 수용체 아형
선택성이 초가변 영역에서 나온다는 것은 구조생물학의 일반적 관찰이며
(예: SSTR1-5 의 hypervariable region), 같은 논리가 리간드 쪽에도 적용됩니다.

이 스크립트가 하는 일
--------------------
1. PD-L1(UniProt Q9NZQ7)과 PD-L2(Q9BQ51)의 서열을 받습니다.
2. 전역 정렬(Needleman-Wunsch, BLOSUM62)로 IgV 도메인을 맞춥니다.
3. `inputs/hotspots.json` 의 `epitope_all`(4ZQK 에서 PD-1 과 4.5 A 이내 접촉하는
   PD-L1 잔기)과 `hotspots_epitope` 를 정렬 위에 올립니다.
4. 각 에피토프 잔기를 보존/치환으로 분류하고 CSV 로 씁니다.

하지 않는 일
-----------
- 결합 친화도를 예측하지 않습니다. 서열 수준의 보존/치환만 봅니다.
- 구조 정렬이 아닙니다. 두 리간드의 결정 구조를 겹쳐 공간적으로 대응시키면
  더 정확하지만, 그 경우 PD-L2 구조(예: 3BP5)가 추가로 필요합니다.
  서열 정렬은 1차 근사이며, 그 한계를 결과 CSV 의 `method` 컬럼에 적습니다.

네트워크
-------
기본값은 UniProt REST 에서 받는 것입니다. 네트워크가 막힌 환경에서는
`--pdl1-fasta` / `--pdl2-fasta` 로 로컬 파일을 주십시오. 받은 서열은
`--cache` 위치에 저장되어 다음 실행부터는 네트워크가 필요 없습니다.

사용
----
    python scripts/pdl2_selectivity.py --out pdl2_selectivity.csv
    python scripts/pdl2_selectivity.py --pdl1-fasta Q9NZQ7.fasta \
        --pdl2-fasta Q9BQ51.fasta --out pdl2_selectivity.csv

검증
----
받은 PD-L1 서열이 `inputs/PDL1_4ZQK_chainA.pdb` 의 잔기와 일치하는지 먼저
확인합니다. 불일치하면 중단합니다 — 번호가 어긋난 채로 돌면 조용히 틀린
잔기를 선택성 위치로 보고하게 됩니다(레포의 H2b 번호 복원에서 실제로 겪은
종류의 실패입니다).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import urllib.request
from pathlib import Path

UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
ACC = {"pdl1": "Q9NZQ7", "pdl2": "Q9BQ51"}

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

# BLOSUM62. 정렬 품질이 결과를 바꾸므로 외부 의존 없이 내장합니다.
_B62_ORDER = "ARNDCQEGHILKMFPSTWYVBZX*"
_B62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0 -4
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1 -4
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1 -4
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1 -4
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2 -4
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1 -4
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1 -4
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1 -4
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1 -4
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1 -4
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1 -4
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1 -4
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1 -4
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2 -4
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0 -4
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0 -4
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2 -4
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1 -4
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1 -4
-2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1 -4
-1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
 0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1 -4
-4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1
"""


def blosum62() -> dict:
    rows = [r.split() for r in _B62_ROWS.strip().splitlines()]
    return {(a, b): int(rows[i][j])
            for i, a in enumerate(_B62_ORDER)
            for j, b in enumerate(_B62_ORDER)}


B62 = blosum62()


def score(a: str, b: str) -> int:
    return B62.get((a, b), B62.get((b, a), -1))


def needleman_wunsch(s1: str, s2: str, gap_open: int = -11, gap_extend: int = -1):
    """affine gap 전역 정렬. (aligned1, aligned2) 반환."""
    n, m = len(s1), len(s2)
    NEG = float("-inf")
    M = [[NEG] * (m + 1) for _ in range(n + 1)]   # 매치로 끝남
    X = [[NEG] * (m + 1) for _ in range(n + 1)]   # s1 쪽 갭
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]   # s2 쪽 갭
    ptr = [[None] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gap_open + (i - 1) * gap_extend
    for j in range(1, m + 1):
        Y[0][j] = gap_open + (j - 1) * gap_extend

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sc = score(s1[i - 1], s2[j - 1])
            best_prev = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            M[i][j] = best_prev + sc
            X[i][j] = max(M[i - 1][j] + gap_open, X[i - 1][j] + gap_extend)
            Y[i][j] = max(M[i][j - 1] + gap_open, Y[i][j - 1] + gap_extend)

    # 역추적
    a1, a2 = [], []
    i, j = n, m
    state = max((M[n][m], "M"), (X[n][m], "X"), (Y[n][m], "Y"))[1]
    while i > 0 or j > 0:
        if i > 0 and j > 0 and state == "M":
            a1.append(s1[i - 1]); a2.append(s2[j - 1])
            sc = score(s1[i - 1], s2[j - 1])
            prev = M[i][j] - sc
            i, j = i - 1, j - 1
            state = ("M" if abs(M[i][j] - prev) < 1e-9 else
                     "X" if abs(X[i][j] - prev) < 1e-9 else "Y")
        elif i > 0 and (state == "X" or j == 0):
            a1.append(s1[i - 1]); a2.append("-")
            i -= 1
            state = "X" if (i > 0 and X[i][j] >= M[i][j]) else "M"
        else:
            a1.append("-"); a2.append(s2[j - 1])
            j -= 1
            state = "Y" if (j > 0 and Y[i][j] >= M[i][j]) else "M"
    return "".join(reversed(a1)), "".join(reversed(a2))


def read_fasta(text: str) -> str:
    return "".join(l.strip() for l in text.splitlines() if l and not l.startswith(">"))


def get_seq(which: str, local: str | None, cache_dir: Path) -> str:
    acc = ACC[which]
    cache = cache_dir / f"{acc}.fasta"
    if local:
        return read_fasta(Path(local).read_text())
    if cache.exists():
        return read_fasta(cache.read_text())
    url = UNIPROT.format(acc=acc)
    try:
        with urllib.request.urlopen(url, timeout=60) as fh:
            text = fh.read().decode()
    except Exception as e:
        sys.exit(
            f"[중단] {acc} 서열을 받지 못했습니다: {e}\n"
            f"  네트워크가 막힌 환경이면 FASTA 를 내려받아 넘기십시오:\n"
            f"    curl -o {acc}.fasta {url}\n"
            f"    python scripts/pdl2_selectivity.py --{which}-fasta {acc}.fasta"
        )
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache.write_text(text)
    return read_fasta(text)


def chain_residues(pdb: Path, chain: str) -> dict[int, str]:
    """{잔기번호: 1문자}. CA 원자 기준."""
    out = {}
    for line in pdb.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[21] != chain or line[12:16].strip() != "CA":
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        resn = line[17:20].strip()
        if resn in AA3TO1:
            out[int(line[22:26])] = AA3TO1[resn]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hotspots", default="inputs/hotspots.json")
    ap.add_argument("--pdb", default="inputs/PDL1_4ZQK_chainA.pdb",
                    help="번호 검증용 PD-L1 구조")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--pdl1-fasta", default=None)
    ap.add_argument("--pdl2-fasta", default=None)
    ap.add_argument("--cache", default=".seqcache")
    ap.add_argument("--out", default="pdl2_selectivity.csv")
    a = ap.parse_args(argv)

    hs = json.loads(Path(a.hotspots).read_text())
    epitope = list(hs["epitope_all"])
    designated = {int(x.lstrip("A")) for x in hs["hotspots_epitope"]}

    cache = Path(a.cache)
    s1 = get_seq("pdl1", a.pdl1_fasta, cache)
    s2 = get_seq("pdl2", a.pdl2_fasta, cache)
    print(f"PD-L1 {ACC['pdl1']} {len(s1)} aa / PD-L2 {ACC['pdl2']} {len(s2)} aa")

    # --- 번호 검증 -------------------------------------------------------
    # UniProt 서열은 1-기반이고 PDB 잔기번호도 전구체 번호를 따릅니다.
    # 둘이 맞는지 구조에서 직접 확인합니다. 맞지 않으면 중단합니다.
    pdb = Path(a.pdb)
    if pdb.exists():
        res = chain_residues(pdb, a.chain)
        bad = [(n, aa, s1[n - 1]) for n, aa in sorted(res.items())
               if n - 1 < len(s1) and s1[n - 1] != aa]
        if bad:
            print(f"[중단] PDB 잔기와 UniProt 서열이 {len(bad)}곳에서 다릅니다.", file=sys.stderr)
            for n, aa, u in bad[:10]:
                print(f"    {a.chain}{n}: PDB {aa} / UniProt {u}", file=sys.stderr)
            print("  번호 체계가 어긋난 채로 진행하면 틀린 잔기를 보고하게 됩니다.",
                  file=sys.stderr)
            return 2
        print(f"  번호 검증 통과 — 구조 {len(res)}잔기가 UniProt 서열과 일치")
    else:
        print(f"  [주의] {pdb} 가 없어 번호 검증을 건너뜁니다")

    # --- 정렬 ------------------------------------------------------------
    al1, al2 = needleman_wunsch(s1, s2)
    ident = sum(1 for x, y in zip(al1, al2) if x == y and x != "-")
    cols = sum(1 for x, y in zip(al1, al2) if x != "-" and y != "-")
    print(f"  전체 정렬 동일성 {ident}/{cols} = {100*ident/cols:.1f}%")

    # PD-L1 잔기번호 -> 정렬 컬럼
    col_of, p = {}, 0
    for k, ch in enumerate(al1):
        if ch != "-":
            p += 1
            col_of[p] = k

    # --- 에피토프 분류 ----------------------------------------------------
    rows, same, diff = [], 0, 0
    for n in epitope:
        k = col_of.get(n)
        if k is None:
            continue
        aa1, aa2 = al1[k], al2[k]
        conserved = (aa1 == aa2)
        same += conserved
        diff += (not conserved)
        rows.append(dict(
            pdl1_res=f"{a.chain}{n}", pdl1_aa=aa1, pdl2_aa=aa2,
            conserved="yes" if conserved else "no",
            blosum62=score(aa1, aa2) if aa2 != "-" else "",
            designated_hotspot="yes" if n in designated else "no",
            method="global pairwise sequence alignment (BLOSUM62, affine gap); "
                   "not a structural superposition",
        ))

    import csv
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print(f"\n에피토프 {len(rows)}잔기 — 보존 {same} / 치환 {diff}")
    print(f"{'잔기':>6} {'PD-L1':>6} {'PD-L2':>6} {'보존':>5} {'B62':>4}  지정핫스팟")
    for r in rows:
        print(f"{r['pdl1_res']:>6} {r['pdl1_aa']:>6} {r['pdl2_aa']:>6} "
              f"{r['conserved']:>5} {str(r['blosum62']):>4}  {r['designated_hotspot']}")
    print(f"\n-> {a.out}")
    print("\n읽는 법: 치환(conserved=no) 잔기가 PD-L2 대비 선택성을 만드는 자리입니다.")
    print("보존 잔기만 주로 접촉하는 binder 는 PD-L2 에도 결합할 수 있습니다.")
    print("서열 정렬 기반 1차 근사이며, 구조 중첩으로 확인해야 합니다.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
