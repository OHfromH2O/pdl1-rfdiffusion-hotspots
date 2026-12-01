# PD-L1 de novo binder 설계 — 핫스팟 지정이 결과를 바꾸는가

**한국어** | [English](README.en.md)

면역항암제의 표적인 PD-L1 단백질에 달라붙도록, 새 단백질을 컴퓨터로
설계했습니다. 묻는 것은 하나입니다. 생성 모델에 "표면의 이 자리를
겨냥하라"고 지정하면 결과가 달라지는가.

RFdiffusion으로 PD-L1에 결합하는 binder 백본을 생성한 뒤, 같은 단백질에서
에피토프가 아닌 패치를 향해 생성한 배치와 비교했습니다. 두 배치는 각각
50건이고, 생성부터 계면 평가와 그림까지 모든 단계를 마쳤습니다.

목표는 쓸 만한 결합제를 찾는 것이 아니었습니다. 핫스팟을 지정했을 때와
지정하지 않았을 때 생성 결과의 분포가 달라지는지를 재는 것이 목적이었고,
그래서 판정 기준과 한계를 실행 전에 미리 적어 두었습니다.

---

## 한눈에 보기

가설 셋과 그 지표는 실행하기 전에
[`preregistration.md`](preregistration.md)에 적어 못 박았습니다.

| 가설 | 묻는 것 | 어느 구조에서 | 재는 방법 | 결과 |
|---|---|---|---|---|
| H2a | binder가 지정한 자리에 앉았는가 | RFdiffusion 백본 | CA–CA 8 Å, 핫스팟 4개 중 2개 이상 | 76% 대 82% = 0.93배, 불통과 |
| H2b | binder가 지정한 자리에 앉았는가 | AF2로 다시 예측한 복합체 | 중원자 4.5 Å, 핫스팟 4개 중 2개 이상 | 48% 대 4% = 12.0배, 통과 |
| H1 | 그 자리에 만들어진 계면이 좋은가 | AF2로 다시 예측한 복합체 | `dG_separated` 중앙값 | −1.77 대 −0.01 REU, 판독 불가 |

H2a와 H2b는 질문이 같고 재는 구조만 다릅니다. 앞은 생성기가 내놓은 출력
그대로이고, 뒤는 그 백본에 서열을 설계해 독립 모델로 다시 예측한
복합체입니다. 둘 다 실행 전에 못 박은 기준이며, 중원자 4.5 Å이 원안이었고
사이드체인이 없는 백본에는 쓸 수 없어 CA–CA 8 Å을 함께 두었습니다.

여기서 중원자는 수소를 뺀 원자, 곧 C·N·O·S를 말합니다. 결정 구조에는
수소가 없는 경우가 많고 예측 구조의 수소 위치도 신뢰도가 낮아 접촉을 잴
때 관용적으로 제외합니다. CA–CA 8 Å은 잔기당 알파 탄소 하나만 보는 더
거친 대용입니다.

세 임계값(4.5 Å, 8 Å, 2개 이상, 2배)을 왜 그 숫자로 정했는지는
[기준의 근거](RESULTS_ANALYSIS.md#왜-이-기준인가)에 적어 두었습니다.
용어가 낯설면 [용어 정리](RESULTS_ANALYSIS.md#용어)를 먼저 보십시오.

---

## 이 문서를 읽는 법

먼저 이 작업이 무엇을 주장하지 않는지부터 적겠습니다. RFdiffusion 논문의
binder 설계는 수천에서 수만 개의 백본을 생성한 뒤 그 가운데 극소수를
실험으로 검증합니다. 이 작업은 그룹당 50건이고 실험 검증이 없으므로,
좋은 결합제를 찾았다고 말할 수는 없습니다. 말할 수 있는 것은 두 배치의
분포가 서로 다른가 하나뿐입니다.

판정 기준은 전부 [`preregistration.md`](preregistration.md)에 실행 전에
적어 두었습니다. 결과를 본 뒤에 기준을 고치지는 않았고, 고친 곳은 날짜와
경위를 함께 남겼습니다([`notes/h2_cutoff_choice.md`](notes/h2_cutoff_choice.md)).

숫자가 나온 경위, 중간에 틀렸다가 고친 것, 한 번 썼다가 쓰지 않기로 한
지표는 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md)에 있습니다. 아래 결과
요약의 각 항목이 그쪽 해당 절로 이어집니다.

---

## 설계

| | 설계군 | 대조군 |
|---|---|---|
| 핫스팟 | A56 Tyr, A115 Met, A121 Ala, A123 Tyr | A32 Tyr, A106 Leu, A109 Ala, A132 Ala |
| 정체 | PD-1 결합 부위(에피토프) | 비-에피토프 표면 |
| 소수성 | 4/4 | 4/4 |
| 방향족 | 2 | 1 |

대조군이 이 작업의 핵심입니다. 핫스팟 없이도 binder가 우연히 그 자리에
앉을 수 있고, 그 가능성을 배제하지 않으면 "지정했더니 거기 붙었다"는 말이
아무 의미가 없습니다.

대조 패치도 소수성 4/4로 맞췄습니다. 그러지 않으면 대조군이 실패했을 때
실패 원인을 에피토프 여부와 극성 중 어느 쪽으로도 돌릴 수 있습니다.
방향족 수는 맞추지 못했습니다([한계 4](RESULTS_ANALYSIS.md#limit-4)).

---

## 결과 요약

각 항목의 근거와 수치는 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md)에
있습니다.

**(1) H2a — 불통과.** RFdiffusion이 내놓은 백본에서는 두 패치가 거의 같은
비율로 겨냥됩니다. 76% 대 82%로 미리 정해 둔 2배 기준에 미치지 못합니다.
95% 신뢰구간이 63–86%와 69–90%로 크게 겹쳐, 대조군 쪽이 더 잘 겨냥됐다고
말할 수도 없습니다.
[상세](RESULTS_ANALYSIS.md#1-가설-h2a--지정한-핫스팟을-실제로-접촉하는가)

**(1-b) 배치 간 재현성.** 네 배치로 나눠 봐도 결론이 같습니다. 대조군 한
배치만 높았고 나머지 셋은 19/25로 같았습니다.
[상세](RESULTS_ANALYSIS.md#1-b-배치-간-재현성)

**(2) 핫스팟별 접촉률.** 같은 패치 안에서도 잔기마다 접촉률이 3.5배까지
벌어집니다. 핫스팟 네 개를 한 덩어리로 볼 수 없습니다.
[상세](RESULTS_ANALYSIS.md#2-핫스팟별-접촉률--네-잔기가-고르게-쓰이지-않습니다)

**(3) 계면 크기.** 통과율은 같은데 계면 잔기 수는 설계군이 2.4배 많습니다.
미리 정해 두지 않은 사후 관찰입니다.
[상세](RESULTS_ANALYSIS.md#3-계면-크기--사후-관찰)

**(4) 백본 품질.** 생성 자체는 정상이었습니다. 타깃 백본이 100건 전 구간에서
0.12–0.15 Å 안에 머물렀습니다.
[상세](RESULTS_ANALYSIS.md#4-백본-품질)

**(5) 핫스팟 선정의 사후 검증.** 직관으로 고른 핫스팟 세 개가 Ala 스캔에서
접촉 잔기 17개 중 1·2·3위였습니다. 계산 방식 셋 모두 같은 순위를 냅니다.
[상세](RESULTS_ANALYSIS.md#5-핫스팟-선정의-사후-검증--세-프로토콜이-같은-답을-냅니다)

**(6) H1 1·2단계 — 양성 대조군이 갈렸습니다.** 지표가 쓸 만한지부터
쟀습니다. 둘 중 하나는 통과하고 하나는 실패해, 실패한 쪽(`pae_interaction`)은
판정에 쓰지 않습니다.
[상세](RESULTS_ANALYSIS.md#6-가설-h1-12단계--양성-대조군-둘이-서로-다른-답을-냈습니다)

**(7) H1 판정 — 판독 불가.** 중앙값 차이 1.76 REU는 측정 정밀도 ±1.7 REU
안이라 읽히지 않습니다. 그런데 계면을 만든 설계 수는 24 대 1로 갈립니다.
사전 등록이 중앙값을 고른 것이 설계 결함이었습니다.
[상세](RESULTS_ANALYSIS.md#7-가설-h1-판정--분포는-다르고-사전-등록한-통계는-그것을-못-봅니다)

**(8) H2b — 통과.** 같은 질문을 AF2 복합체에서 원안 기준으로 재면 48% 대
4%, 곧 12.0배입니다. 백본에서는 보이지 않던 차이입니다.
[상세](RESULTS_ANALYSIS.md#8-가설-h2b--중원자-45-å으로-재면-통과합니다)

**(9) 세 축의 교차.** 에너지 상위 8건이 전부 설계군이고 모두 핫스팟 네 개를
접촉합니다. 대조군의 유일한 성공은 엉뚱한 자리에 붙었습니다. 다만 세 축이
모두 같은 AF2 구조에서 나오므로 상호 확증이 아닙니다
([한계 19](RESULTS_ANALYSIS.md#limit-19)).
[상세](RESULTS_ANALYSIS.md#9-세-축의-교차--같은-설계-집합을-가리킵니다)

<table>
<tr>
<td width="50%"><img src="figures/fig2_top_design.png" alt="설계군 1위 pdl1_epi_23"/></td>
<td width="50%"><img src="figures/fig3_control.png" alt="대조군 1위 pdl1_ctrl_12"/></td>
</tr>
</table>

**(10) 그림.** 대표 설계 둘을 나란히 놓으면 차이가 눈으로 보입니다. 왼쪽이
설계군 1위, 오른쪽이 대조군 1위입니다. 카메라 각도는 눈이 아니라 좌표로
정했고, 그림이 맞는지도 수치로 판정합니다. `.pml`을 함께 커밋해 두었으니
읽어서 확인하실 수 있습니다.
[상세](RESULTS_ANALYSIS.md#10-그림--세-숫자가-한-장에-보입니다)

---

## 한계

전부 스무 개이고 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md#한계)에
번호와 함께 적어 두었습니다. 위 숫자를 읽기 전에 알아야 하는 것은 이
여섯입니다.

1. 실험 검증이 없습니다. 전부 in-silico이고, 이 설계들이 실제로 PD-L1에
   붙는지는 확인되지 않았습니다.
2. 각 군 50건입니다. H2a의 95% 신뢰구간이 ±10포인트대여서 0.93배라는
   차이는 측정 한계 안에 들어옵니다.
3. 방향족 수가 맞지 않습니다(설계군 2, 대조군 1). 두 패치가 동등한
   난이도라는 가정이 이 축에서 깨집니다.
4. H2a 임계값 8 Å은 설계군의 기하를 본 뒤에 정했습니다. 대조군에
   대해서는 사전 등록이지만 완전한 맹검은 아닙니다.
5. `dG_separated`는 REU이지 kcal/mol이 아니고, 이완을 선행해야만 쓸 수
   있습니다. 이완 없이 재면 native 복합체에서 부호가 뒤집힙니다.
6. H2b·H1·`pae`가 모두 같은 AF2 구조에서 계산됩니다. 세 축의 교차는 한
   구조를 세 방식으로 읽은 것이지 세 측정의 상호 확증이 아닙니다.

단일 타깃이라는 점, 통계 검정이 없다는 점, 사전 등록 자체의 설계 결함
두 건은 그쪽 문서에 적었습니다.

---

## 다음 단계

설계군 50건 달성(2026-11-03), H1 1·2단계 100건(2026-11-04), Ala 스캔
best-of-N 재실행(2026-11-04), H1 상위 설계의 구조 검토(2026-11-05)까지
마쳤습니다. 경과는 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md)에 있습니다.

남은 것은 둘입니다. 방향족 수를 맞춘 제3의 패치를 추가하면 한계 3이
사라지고, 입력은 Ala 스캔 순위로 고를 수 있습니다. 그리고 규모를 늘리는
것인데, 지금 CI가 ±10포인트대라 그룹당 100건 이상이어야 의미가 있습니다.

T4에서 1.8분/설계이므로 A100이면 약 0.2분입니다. 그 경우 그룹당 500건으로
올려 통계 검정을 붙이겠습니다. 지금 규모의 제약은 전부 계산 자원에서 옵니다.

---

## 실행 환경

| | |
|---|---|
| RFdiffusion | `Complex_base_ckpt.pt`, Colab T4, 1.8분/설계 |
| rfenv | Python 3.10, torch 2.0.1+cu118, dgl 1.1.3+cu118 |
| H2 스크립트 | 표준 라이브러리만 사용 (numpy 불필요) |
| 테스트 | `pip install -r requirements-dev.txt` → `pytest` (pytest 9.0.3) |
| 계면 점수 | `requirements-rosetta.txt` — PyRosetta, Linux / Python 3.10 전용 |

Colab에서 경고 없이 27배 느려지는 함정이 있습니다. 노트북이
`LD_LIBRARY_PATH`를 덮어쓰면서 드라이버 경로를 잃고,
`torch.cuda.is_available()`이 조용히 `False`가 되어 전부 CPU로 돕니다
(59초/스텝 대 2.2초/스텝). 진단과 수정은
[`notes/colab_gpu_fallback.md`](notes/colab_gpu_fallback.md)에 있습니다.
세션마다 확인해야 합니다.

---

## 산출물

| 파일 | 내용 |
|---|---|
| [`preregistration.md`](preregistration.md) | 판정 기준·한계 (실행 전 고정) |
| [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md) | 결과 상세, 한계 20건, 기준의 근거와 용어 |
| [`scripts/h2_hotspot_contacts.py`](scripts/h2_hotspot_contacts.py) | H2a·H2b 계산 + 그룹 비교 |
| [`scripts/ala_scan.py`](scripts/ala_scan.py) · [`run_ala_scan.sh`](scripts/run_ala_scan.sh) | 핫스팟 선정의 사후 검증 (PyRosetta) |
| [`scripts/h1_rosetta.py`](scripts/h1_rosetta.py) | H1 Rosetta 스테이지 + 양성 대조군 게이트 |
| [`scripts/h1_join.py`](scripts/h1_join.py) | 두 지표를 태그로 조인 — 사전 등록 판정과 사후 관찰을 분리 |
| [`scripts/07_render.py`](scripts/07_render.py) | 그림 생성 — `.pml`을 데이터에서 만들어 헤드리스 렌더링 |
| [`tests/`](tests/) · [`.github/workflows/tests.yml`](.github/workflows/tests.yml) | 파싱·cutoff 경계·번호 매핑 검증, push마다 결과 (7)·(8) 재집계 |
| [`notebooks/`](notebooks/) | RFdiffusion, H1 1·2단계(ProteinMPNN·AF2) Colab 노트북과 그 생성 스크립트 |
| `h2_contacts.csv` · `h2_af2_heavy.csv` · `h2_af2_ca8.csv` | H2 원시값 (기준별) |
| `ala_scan*.csv` | 잔기별 ddG — 이완 없음 / 이완+중앙값 / 이완+best-of-N |
| `h1_rosetta.csv` · `epi_af2.sc` · `ctrl_af2.sc` · `h1_joined.csv` | H1 원시값과 합친 표 |
| [`figures/`](figures/) | 그림 4장 + 생성에 쓴 `.pml` (커밋되어 검증 가능) |
| [`notes/`](notes/) | 임계값 선택 경위, Colab 버그, dl_binder_design 설치 15개 실패 지점 |
| [`outputs/README.md`](outputs/README.md) | `outputs/`에 무엇이 커밋되어 있고 무엇이 아닌지, 재생성 방법 |

---

## 재현

```bash
git clone <이 저장소>
cd pdl1-binder-design
```

클론 직후 바로 돌아갑니다. 모든 집계와 그림이 커밋된 CSV·구조에서
재생성됩니다.

```bash
# H2a — RFdiffusion 백본에서 (.trb 가 번호를 복원합니다)
python scripts/h2_hotspot_contacts.py --compare --out h2_contacts.csv

# H2b — AF2 복합체에서 (사이드체인이 생긴 뒤, 결과 8)
python scripts/h2_hotspot_contacts.py --compare --out h2_af2_heavy.csv

# 두 지표를 합친 표와 군 비교
python scripts/h1_join.py --csv h1_rosetta.csv \
  --sc outputs/h1_af2/epi_af2.sc outputs/h1_af2/ctrl_af2.sc --out h1_joined.csv

# 그림 4장 (PyMOL, WSL2)
python scripts/07_render.py
```

접촉 계산과 집계는 표준 라이브러리만 씁니다. 설치할 것이 없으므로 결과
(7)·(8)의 수치는 위 두 명령으로 바로 나옵니다. 각 CSV의 `mode` 컬럼이 어느
기준으로 잰 결과인지 말해 주고, `--compare`가 그 컬럼을 읽어 제목에 찍습니다.

```bash
pip install -r requirements-dev.txt
pytest
```

[`tests/test_h2_hotspot_contacts.py`](tests/test_h2_hotspot_contacts.py)가
PDB 파싱(수소 제외, 사이드체인 유무 판정), 접촉 판정의 cutoff 경계,
`.trb` 잔기 번호 매핑과 그 폴백, 그리고 커밋된 두 CSV가 결과 (7)의 0.93배와
결과 (8)의 12.0배를 그대로 내는지를 확인합니다. 번호 폴백은 2026-11-05에
실제로 틀렸던 자리이므로 회귀 테스트를 따로 두었습니다. GitHub Actions가
push마다 같은 명령을 Python 3.10과 3.12에서 돌립니다.

GPU가 필요한 단계는 백본 생성(RFdiffusion)과 H1 1·2단계(ProteinMPNN·AF2)
입니다. 후자는 커밋된 백본에서 시작해
[`notebooks/H1_dl_binder_design.ipynb`](notebooks/H1_dl_binder_design.ipynb)로
재생성할 수 있습니다(Colab L4 실측 약 2.5시간). PyRosetta와 PyMOL은
네이티브 Windows에서 돌지 않으므로 WSL2나 Linux가 필요합니다.

---

## 라이선스 고지

이 저장소의 코드와 문서는 제가 작성했습니다. 사용한 외부 도구와 데이터의
라이선스는 각 제공자에게 있습니다.

| 도구 / 데이터 | 라이선스 |
|---|---|
| RFdiffusion (`RosettaCommons/RFdiffusion`) | BSD. 저자 README에 따르면 비영리·영리 모두 무료 |
| ProteinMPNN (`dauparas/ProteinMPNN`) | MIT License (Copyright (c) 2022 Justas Dauparas) |
| dl_binder_design (`nrbennet/dl_binder_design`) | MIT License |
| AlphaFold2 코드 | Apache License 2.0 (DeepMind) |
| AlphaFold2 파라미터 | CC BY 4.0 (DeepMind) |
| PD-L1/PD-1 복합체 4ZQK | RCSB PDB |

PyRosetta는 별도 라이선스가 필요합니다. 학계에는 무료이지만 사용자가 직접
받아야 하며, 제 라이선스는 독자에게 이전되지 않습니다.
`scripts/ala_scan.py`·`scripts/h1_rosetta.py`와 노트북의 ProteinMPNN·AF2
환경이 PyRosetta에 의존하므로, 그 단계를 재현하려면 RosettaCommons에서 본인
명의로 라이선스를 받으셔야 합니다. 다만 해당 단계의 결과는 CSV로 전부
커밋되어 있으므로, 라이선스가 없어도 숫자는 확인하실 수 있습니다.

AlphaFold2 파라미터와 ProteinMPNN 가중치는 이 저장소에 포함되어 있지
않습니다. 노트북이 각 제공자에게서 내려받습니다.
