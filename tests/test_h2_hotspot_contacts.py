"""scripts/h2_hotspot_contacts.py — H2 접촉 계산의 검증.

결과 (7)·(8)의 숫자가 전부 이 스크립트에서 나오므로, 여기가 틀리면
"에피토프를 지정한 효과가 있었다"는 결론 자체가 흔들립니다. 보는 것은 넷입니다.

1. PDB 파싱      수소를 걸러내는가, 사이드체인 유무를 맞게 판정하는가
2. 접촉 판정     cutoff 경계에서 정확한가, 타깃 잔기만 세는가
3. 잔기 번호     .trb를 읽는가, 없을 때 폴백이 조용히 틀리지 않는가
4. 그룹 비교     H2a로 계산한 것과 H2b로 계산한 것을 구분해 찍는가

3번은 2026-11-05에 실제로 틀렸던 부분입니다. AF2 initial guess 출력은
타깃 사슬이 binder 뒤로 밀려 79번부터 시작하는데, 옛 폴백은 그걸
"이미 원본 번호"로 보고 79번을 PD-L1 79번으로 셌습니다. 실제로는 18번입니다.

표준 라이브러리만 쓰는 스크립트라 이 테스트도 의존성이 pytest뿐입니다.
"""
import csv
import pickle
from pathlib import Path

import pytest

import h2_hotspot_contacts as h2


# --------------------------------------------------------------------
# PDB 조각을 만드는 도구
# --------------------------------------------------------------------
def atom_line(serial, name, resname, chain, resnum, x, y, z, element=None):
    """고정폭 PDB ATOM 레코드. 컬럼이 어긋나면 파서가 조용히 틀립니다."""
    el = element if element is not None else name[0]
    return (f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resnum:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00          {el:>2}")


def write_pdb(path, lines):
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return str(path)


def backbone_residue(serial, chain, resnum, x, y, z):
    """RFdiffusion 출력처럼 N/CA/C/O 만 있는 잔기."""
    return [atom_line(serial + i, nm, "GLY", chain, resnum,
                      x + 0.1 * i, y, z)
            for i, nm in enumerate(("N", "CA", "C", "O"))]


# --------------------------------------------------------------------
# 1. read_pdb
# --------------------------------------------------------------------
def test_read_pdb_groups_atoms_by_chain_and_residue(tmp_path):
    f = write_pdb(tmp_path / "x.pdb",
                  backbone_residue(1, "A", 18, 0, 0, 0)
                  + backbone_residue(5, "A", 19, 4, 0, 0)
                  + backbone_residue(9, "B", 1, 50, 0, 0))
    chains, _ = h2.read_pdb(f, ca_only=False)
    assert set(chains) == {"A", "B"}
    assert sorted(chains["A"]) == [18, 19]
    assert len(chains["A"][18]) == 4


def test_read_pdb_reports_backbone_only_structures(tmp_path):
    """RFdiffusion 출력에는 사이드체인이 없습니다. 이 판정이 모드를 고릅니다."""
    f = write_pdb(tmp_path / "bb.pdb", backbone_residue(1, "A", 18, 0, 0, 0))
    _, has_sc = h2.read_pdb(f, ca_only=False)
    assert has_sc is False


def test_read_pdb_detects_sidechains(tmp_path):
    f = write_pdb(tmp_path / "sc.pdb",
                  backbone_residue(1, "A", 18, 0, 0, 0)
                  + [atom_line(5, "CB", "ALA", "A", 18, 1.5, 0, 0)])
    _, has_sc = h2.read_pdb(f, ca_only=False)
    assert has_sc is True


def test_read_pdb_skips_hydrogens(tmp_path):
    """중원자 4.5 Å 기준이므로 수소가 섞이면 접촉이 과대평가됩니다."""
    f = write_pdb(tmp_path / "h.pdb",
                  backbone_residue(1, "A", 18, 0, 0, 0)
                  + [atom_line(5, "HA", "ALA", "A", 18, 0.5, 0, 0, element="H"),
                     atom_line(6, "1HB", "ALA", "A", 18, 0.6, 0, 0, element="H")])
    chains, _ = h2.read_pdb(f, ca_only=False)
    assert len(chains["A"][18]) == 4


def test_read_pdb_ca_only_keeps_one_atom_per_residue(tmp_path):
    f = write_pdb(tmp_path / "ca.pdb",
                  backbone_residue(1, "A", 18, 0, 0, 0)
                  + [atom_line(5, "CB", "ALA", "A", 18, 1.5, 0, 0)])
    chains, _ = h2.read_pdb(f, ca_only=True)
    assert len(chains["A"][18]) == 1


# --------------------------------------------------------------------
# 2. contacts — 경계가 중요합니다
# --------------------------------------------------------------------
def test_contacts_includes_a_residue_just_inside_the_cutoff():
    target = {18: [(0.0, 0.0, 0.0)]}
    assert h2.contacts([(4.4, 0.0, 0.0)], target, 4.5) == {18}


def test_contacts_excludes_a_residue_just_outside_the_cutoff():
    target = {18: [(0.0, 0.0, 0.0)]}
    assert h2.contacts([(4.6, 0.0, 0.0)], target, 4.5) == set()


def test_contacts_counts_a_residue_exactly_at_the_cutoff():
    """<= 로 정의돼 있습니다. 경계를 바꾸면 여기서 걸립니다."""
    target = {18: [(0.0, 0.0, 0.0)]}
    assert h2.contacts([(4.5, 0.0, 0.0)], target, 4.5) == {18}


def test_contacts_returns_target_residue_ids_not_binder_ids():
    target = {56: [(0.0, 0.0, 0.0)], 115: [(100.0, 0.0, 0.0)]}
    assert h2.contacts([(1.0, 0.0, 0.0)], target, 4.5) == {56}


def test_contacts_counts_each_residue_once_regardless_of_atom_count():
    target = {56: [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 0.0, 0.0)]}
    hits = h2.contacts([(0.5, 0.0, 0.0), (1.5, 0.0, 0.0)], target, 4.5)
    assert hits == {56}


def test_ca8_catches_what_heavy45_misses_on_backbone_only_input():
    """두 모드를 둔 이유입니다.

    백본만 있는 구조에서 4.5 Å을 재면 계면을 건너 닿는 사이드체인이
    없으므로 접촉이 거의 0이 됩니다. CA-CA 8 Å은 그때 쓰는 관용적 기준입니다.
    """
    target = {56: [(0.0, 0.0, 0.0)]}
    binder = [(6.5, 0.0, 0.0)]
    assert h2.contacts(binder, target, h2.MODES["heavy4.5"]["cutoff"]) == set()
    assert h2.contacts(binder, target, h2.MODES["ca8"]["cutoff"]) == {56}


# --------------------------------------------------------------------
# 3. target_numbering
# --------------------------------------------------------------------
def test_numbering_is_used_as_is_when_the_target_starts_at_18(tmp_path):
    f = write_pdb(tmp_path / "a.pdb", backbone_residue(1, "A", 18, 0, 0, 0))
    m, src = h2.target_numbering(f, "A", [18, 19, 20], first=18)
    assert src == "as-is"
    assert m == {18: 18, 19: 19, 20: 20}


def test_numbering_is_shifted_when_the_target_is_pushed_behind_the_binder(tmp_path):
    """2026-11-05 수정분의 회귀 테스트.

    AF2 initial guess 출력은 binder 78잔기 뒤에 타깃이 붙어 79-193이 됩니다.
    옛 조건(lo >= 18)은 이걸 통과시켜 79번을 PD-L1 79번으로 셌습니다.
    지금은 오프셋을 걷어내 18번부터로 되돌려야 합니다.
    """
    f = write_pdb(tmp_path / "af2.pdb", backbone_residue(1, "A", 79, 0, 0, 0))
    resnums = list(range(79, 194))
    m, src = h2.target_numbering(f, "A", resnums, first=18)
    assert src.startswith("positional")
    assert m[79] == 18
    assert m[193] == 18 + len(resnums) - 1


def test_numbering_prefers_the_trb_mapping_when_present(tmp_path):
    """.trb에 입력↔출력 대응이 있으면 추측하지 않습니다."""
    f = write_pdb(tmp_path / "d.pdb", backbone_residue(1, "A", 1, 0, 0, 0))
    trb = tmp_path / "d.trb"
    trb.write_bytes(pickle.dumps({
        "complex_con_ref_pdb_idx": [("A", 56), ("A", 115)],
        "complex_con_hal_pdb_idx": [("A", 1), ("A", 60)],
    }))
    m, src = h2.target_numbering(f, "A", [1, 60], first=18)
    assert src == "trb"
    assert m == {1: 56, 60: 115}


def test_numbering_falls_back_and_says_so_when_the_trb_is_unreadable(tmp_path):
    """깨진 .trb에서 조용히 넘어가지 않고 폴백을 보고해야 합니다."""
    f = write_pdb(tmp_path / "e.pdb", backbone_residue(1, "A", 18, 0, 0, 0))
    (tmp_path / "e.trb").write_bytes(b"not a pickle")
    m, src = h2.target_numbering(f, "A", [18, 19], first=18)
    assert src == "as-is"
    assert m == {18: 18, 19: 19}


def test_numbering_ignores_trb_entries_for_other_chains(tmp_path):
    f = write_pdb(tmp_path / "g.pdb", backbone_residue(1, "A", 1, 0, 0, 0))
    (tmp_path / "g.trb").write_bytes(pickle.dumps({
        "complex_con_ref_pdb_idx": [("A", 56), ("B", 9)],
        "complex_con_hal_pdb_idx": [("A", 1), ("B", 2)],
    }))
    m, src = h2.target_numbering(f, "A", [1], first=18)
    assert src == "trb"
    assert m == {1: 56}


# --------------------------------------------------------------------
# 4. 사전 등록된 상수
# --------------------------------------------------------------------
def test_preregistered_constants_are_unchanged():
    """사전 등록 §5에 고정한 값입니다. 바꾸면 사후 변경이 됩니다."""
    assert h2.MIN_HIT == 2
    assert h2.MODES["heavy4.5"]["cutoff"] == 4.5
    assert h2.MODES["heavy4.5"]["ca_only"] is False
    assert h2.MODES["ca8"]["cutoff"] == 8.0
    assert h2.MODES["ca8"]["ca_only"] is True


# --------------------------------------------------------------------
# 5. compare — 어느 기준으로 잰 결과인지 제목이 말해야 합니다
# --------------------------------------------------------------------
FIELDS = ["name", "group", "binder_chain", "target_chain", "binder_len",
          "n_contact_total", "n_hotspot_hit", "success", "mode",
          "numbering_source", "hotspots", "hit1", "hit2", "hit3", "hit4"]


def make_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    return str(path)


def row(name, group, hits, mode="ca8"):
    return dict(name=name, group=group, binder_chain="B", target_chain="A",
                binder_len=80, n_contact_total=12, n_hotspot_hit=hits,
                success=int(hits >= h2.MIN_HIT), mode=mode,
                numbering_source="trb", hotspots="A56;A115;A121;A123",
                hit1=1 if hits > 0 else 0, hit2=1 if hits > 1 else 0,
                hit3=1 if hits > 2 else 0, hit4=1 if hits > 3 else 0)


def test_compare_labels_a_heavy_atom_run_as_h2b(tmp_path, capsys):
    """하드코딩된 "H2a"가 H2b 결과 위에 찍히던 문제의 회귀 테스트.

    결과 (8)은 중원자 4.5 Å 분석입니다. 그 수치를 만든 도구가 출력을
    H2a로 찍으면, 읽는 사람은 다른 분석의 숫자를 보고 있다고 믿습니다.
    """
    p = make_csv(tmp_path / "heavy.csv",
                 [row("e1", "epitope", 3, "heavy4.5"),
                  row("c1", "control", 0, "heavy4.5")])
    h2.compare(p)
    out = capsys.readouterr().out
    assert "H2b" in out
    assert "H2a" not in out


def test_compare_labels_a_ca_run_as_h2a(tmp_path, capsys):
    p = make_csv(tmp_path / "ca.csv",
                 [row("e1", "epitope", 3), row("c1", "control", 0)])
    h2.compare(p)
    out = capsys.readouterr().out
    assert "H2a" in out
    assert "H2b" not in out


def test_compare_warns_when_two_cutoffs_are_mixed_in_one_csv(tmp_path, capsys):
    """기준이 섞인 CSV에서는 그룹 차이가 기준 차이일 수 있습니다."""
    p = make_csv(tmp_path / "mixed.csv",
                 [row("e1", "epitope", 3, "ca8"),
                  row("c1", "control", 0, "heavy4.5")])
    h2.compare(p)
    cap = capsys.readouterr()
    assert "혼재" in cap.out
    assert "섞여" in cap.err


def test_compare_names_both_groups_in_the_ratio_line(tmp_path, capsys):
    """비율의 분자가 CSV 기록 순서로 정해지므로, 어느 쪽이 분자인지 찍혀야 합니다."""
    p = make_csv(tmp_path / "r.csv",
                 [row("e1", "epitope", 4), row("e2", "epitope", 3),
                  row("c1", "control", 2), row("c2", "control", 0)])
    h2.compare(p)
    out = capsys.readouterr().out
    assert "epitope / control" in out
    assert "2.00배" in out          # 2/2 vs 1/2
    assert "통과" in out


def test_compare_marks_a_ratio_below_two_as_a_failure(tmp_path, capsys):
    p = make_csv(tmp_path / "f.csv",
                 [row("e1", "epitope", 2), row("e2", "epitope", 0),
                  row("c1", "control", 2), row("c2", "control", 0)])
    h2.compare(p)
    assert "불통과" in capsys.readouterr().out


def test_compare_refuses_a_csv_with_only_one_group(tmp_path):
    p = make_csv(tmp_path / "one.csv", [row("e1", "epitope", 3)])
    with pytest.raises(SystemExit):
        h2.compare(p)


def test_compare_refuses_a_missing_csv(tmp_path):
    with pytest.raises(SystemExit):
        h2.compare(str(tmp_path / "nope.csv"))


# --------------------------------------------------------------------
# 6. 저장소에 들어 있는 실제 CSV와의 대조
# --------------------------------------------------------------------
ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("fname, mode, label", [
    ("h2_contacts.csv", "ca8", "H2a"),
    ("h2_af2_heavy.csv", "heavy4.5", "H2b"),
])
def test_committed_csvs_record_one_mode_each(fname, mode, label):
    """README 결과 (7)·(8)이 가리키는 CSV가 실제로 그 기준인지 확인."""
    path = ROOT / fname
    if not path.is_file():
        pytest.skip(f"{fname} 이 없습니다")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, f"{fname} 이 비어 있습니다"
    assert {r["mode"] for r in rows} == {mode}
    assert {r["group"] for r in rows} == {"epitope", "control"}
    for r in rows:
        assert int(r["success"]) == int(int(r["n_hotspot_hit"]) >= h2.MIN_HIT)


def test_committed_heavy_csv_reproduces_the_headline_ratio():
    """결과 (8)의 12.0배가 CSV에서 그대로 나오는지."""
    path = ROOT / "h2_af2_heavy.csv"
    if not path.is_file():
        pytest.skip("h2_af2_heavy.csv 이 없습니다")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    rate = {}
    for g in ("epitope", "control"):
        sub = [r for r in rows if r["group"] == g]
        rate[g] = sum(int(r["success"]) for r in sub) / len(sub)
    assert rate["epitope"] / rate["control"] == pytest.approx(12.0, abs=0.05)


def test_committed_ca8_csv_reproduces_the_null_result():
    """결과 (7)은 0.93배로 불통과입니다. 좋은 쪽만 남기지 않았다는 기록입니다."""
    path = ROOT / "h2_contacts.csv"
    if not path.is_file():
        pytest.skip("h2_contacts.csv 이 없습니다")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    rate = {}
    for g in ("epitope", "control"):
        sub = [r for r in rows if r["group"] == g]
        rate[g] = sum(int(r["success"]) for r in sub) / len(sub)
    ratio = rate["epitope"] / rate["control"]
    assert ratio == pytest.approx(0.93, abs=0.01)
    assert ratio < 2.0
