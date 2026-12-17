# ChimeraX 스크립트

PyMOL 쪽(`scripts/07_render.py`)과 같은 그림을 ChimeraX 명령으로 재현하고,
계면 면적과 접촉을 ChimeraX 자체 명령으로 한 번 더 재는 스크립트입니다.
같은 양을 서로 다른 도구로 재서 값이 맞는지 보는 것이 목적입니다.

**이 스크립트는 아직 실행해서 확인하지 않았습니다.** 명령 이름과 옵션에
손이 갈 수 있고, 그 경우 아래 "고칠 가능성이 있는 곳"을 보십시오.

## 실행

저장소 루트에서:

```bash
chimerax --script chimerax/01_native_patches.cxc
chimerax --script chimerax/02_top_design.cxc
```

ChimeraX 명령창에서 하실 때는 먼저 작업 디렉터리를 저장소 루트로 옮기십시오.
`cd` 명령이 없으므로 `open` 경로를 절대 경로로 바꾸거나, ChimeraX를
저장소 루트에서 실행하시면 됩니다.

## 두 스크립트가 하는 일

| 파일 | 입력 | 산출 |
|---|---|---|
| `01_native_patches.cxc` | `inputs/PDL1_PD1_4ZQK.pdb` | 두 패치를 칠한 native 복합체 그림, 패치 중심 간 거리, PD-L1/PD-1 매몰 면적 |
| `02_top_design.cxc` | `outputs/h1_af2/epi/pdl1_epi_23_...af2pred.pdb` + `inputs/PDL1_4ZQK_chainA.pdb` | 최상위 설계(−37.04 REU) 그림 2장, 핫스팟 접촉 목록, 계면 매몰 면적 |

## 잔기 번호

두 입력의 번호 체계가 다릅니다. 이걸 놓치면 엉뚱한 잔기를 칠합니다.

| 파일 | 사슬 구성 | 타깃 잔기 범위 |
|---|---|---|
| `inputs/PDL1_4ZQK_chainA.pdb` | A = PD-L1 | 18 – 132 |
| `inputs/PDL1_PD1_4ZQK.pdb` | A = PD-L1, B = PD-1 | A 18 – 132 |
| `outputs/h1_af2/*/*.pdb` | A = binder, B = PD-L1 | **B 79 – 193** |

AF2 initial guess 출력은 타깃 사슬이 binder 뒤로 밀립니다. 오프셋은 **+61**입니다.

| | 원본 번호 | AF2 출력 번호 |
|---|---|---|
| 설계군이 겨냥한 핫스팟 | A56, A115, A121, A123 | B117, B176, B182, B184 |
| 대조군이 겨냥한 패치 | A32, A106, A109, A132 | B93, B167, B170, B193 |

같은 함정을 `scripts/h2_hotspot_contacts.py`에서 한 번 밟았고 2026-11-05에
고쳤습니다. 옛 조건은 `lo >= 18`이면 "이미 원본 번호"로 보았는데, 79로
시작하는 AF2 출력이 그 조건을 통과해 79번을 PD-L1 79번으로 착각했습니다.
실제로는 18번입니다.

## 확인할 숫자

로그에 찍히는 값을 기존 결과와 대조하십시오.

| ChimeraX 출력 | 대조할 기존 값 |
|---|---|
| `measure buriedArea` (설계) | `h1_rosetta.csv`의 `sasa` (PyRosetta `dSASA_int`) |
| `contacts ... restrict epitope_hs 4.5` | `h2_af2_heavy.csv`의 접촉 판정 |
| `contacts ... restrict control_hs 4.5` | **비어 있어야 합니다.** 상위 8건은 대조 패치에 닿지 않았습니다 |
| `matchmaker` RMSD | 설계 쪽 타깃이 native와 얼마나 겹치는지 |

`buriedArea`와 `dSASA_int`는 정의가 완전히 같지 않습니다. Rosetta는 이완된
구조에서 재고 probe 반지름과 원자 반지름 집합이 다르므로, 값이 일치할
이유는 없습니다. 같은 방향으로 움직이는지, 설계 간 순위가 유지되는지를
보는 편이 맞습니다. 두 값이 어긋나면 그것 자체가 기록할 거리입니다.

## 고칠 가능성이 있는 곳

실행해 보시고 막히면 이 줄들을 먼저 보십시오.

- `contacts ... distanceOnly 4.5 intraMol false` — `contacts`의 옵션 이름이
  버전에 따라 다를 수 있습니다. 안 되면 `contacts #1/A restrict epitope_hs
  overlapCutoff -1.5`처럼 겹침 기준으로 바꾸거나, `distance` 명령으로
  잔기별로 재십시오.
- `define centroid` — 선택 집합에 대한 중심을 만드는 명령입니다. 이름이
  다르면 `measure center`를 쓰십시오.
- `cartoon style protein modeHelix tube radius 1.4` — 옵션이 길어서 가장
  먼저 깨질 줄입니다. 그림만 영향받으니 지워도 나머지는 돌아갑니다.
- `view epitope_hs` + `zoom 0.6` — 이름 붙인 선택으로 시점을 잡는 방식입니다.
  안 되면 `view #1/B:117,176,182,184`로 직접 쓰십시오.

## PyMOL 쪽과의 차이

`scripts/07_render.py`는 시점 행렬을 좌표에서 계산해 `set_view`로 고정합니다.
눈으로 맞춘 각도가 아니라 계산된 각도라서, 입력이 같으면 같은 그림이 나옵니다.
이 ChimeraX 스크립트는 `view` 명령에 맡기므로 그 성질이 없습니다.
그림을 논문이나 문서에 고정으로 쓰실 거라면 PyMOL 쪽을 정본으로 두고,
ChimeraX는 계면 면적과 접촉을 교차 검증하는 쪽으로 쓰시는 편이 낫습니다.
