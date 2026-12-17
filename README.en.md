# PD-L1 de novo binder design — does naming the hotspots change the outcome?

[한국어](README.md) | **English**

> This is a condensed summary. The Korean [`README.md`](README.md) is the
> source document and carries the full method, all twenty-two limitations, and
> the record of what went wrong along the way. Code, CSVs and figures are
> language-neutral and are the same for both.

I designed new proteins to bind PD-L1, a target used in cancer immunotherapy.
There is one question behind the work: **if you tell a generative model to aim
at a particular patch on the surface, does anything change?**

To answer it I needed a control. For every design aimed at the real binding
site I made a matched design aimed at a different patch on the same protein,
and compared the two batches.

---

## Why PD-L1

PD-L1 is the ligand a tumour cell uses to engage PD-1 on a T cell and shut the
immune attack down. Break that contact and the T cell resumes. The axis is
clinically validated: three antibodies target PD-L1 directly (atezolizumab,
durvalumab, avelumab) and two target the receptor side (pembrolizumab,
nivolumab).

It is one of the rare targets where **both** the target–disease link and a
patient-selection biomarker are established. Treatment is selected on PD-L1
expression, and the cutoff is assay-specific — Ventana SP142 scores NSCLC at
≥50% tumour cells or ≥10% immune cells, SP263 at ≥25%. Response is assessed
by **iRECIST** rather than conventional RECIST, because tumours under
checkpoint blockade can appear to grow before responding and standard criteria
would call that progression and stop treatment early.

The axis carries a precondition. **Checkpoint blockade works only in hot
tumours, where T cells are already present; in cold tumours no amount of
added affinity helps.** So the opening for a new binder is not "bind harder"
— it is tissue penetration, manufacturing cost, and combination regimens.
Even the subcutaneous route is already taken by an Fc-engineered antibody
(subcutaneous atezolizumab, approved September 2024).

**This repository is not looking for that binder.** PD-L1 was chosen because
the interface is solved at 2.45 Å (4ZQK) and the epitope is unambiguous, which
makes "does naming a site to a generative model change the result?" cleanly
measurable. The clinical context above records what these designs would still
need to become a drug — not a claim that they are near it.

### Development stage of the output

**Pre-hit.** What was generated is backbones and sequences; no activity was
measured.

| stage | requirement | this repository |
|---|---|---|
| **Hit** | in vitro IC50 < 1 μM, ≥2 chemotypes | not met — activity unmeasured |
| **Lead** | IC50 < 100 nM, basic ADMET, **in vivo efficacy** | not met |
| **Candidate** | IC50 < 100 nM, IND-enabling package, TPP differentiation | not met |

### Causal chain for blocking activity — how far the evidence reaches

A mechanism-based claim should break into testable steps from the molecular
initiating event to the organism-level outcome. Applied to PD-1/PD-L1
blockade, "none" appearing three times is where this repository stands.

| level | event | assay | evidence here |
|---|---|---|---|
| molecular initiating event | PD-1/PD-L1 interface blocked | SPR/BLI affinity, **competitive ELISA** | **partial** — geometric overlap only; designs cover 36% of the PD-1 interface (finding 4). Competition not measured |
| cellular | T-cell inhibitory signal released, IL-2 / IFN-γ secretion | mixed lymphocyte reaction, cytokine assay | none |
| tissue | tumour-infiltrating T-cell activation | IHC, flow cytometry | none |
| organism | tumour regression | syngeneic or humanised model, **iRECIST** | none |

Affinity alone does not establish blockade. A designed binder must overlap the
surface PD-1 itself uses; sitting elsewhere means binding without blocking.
There is a further constraint on animal work: a binder raised against human
PD-L1 cannot be tested in a normal mouse because of cross-species immune
differences — humanised or syngeneic models are required.

### Selectivity — what about PD-L2?

PD-L2 (PDCD1LG2) is the other B7-family ligand for the same PD-1 receptor. A
binder that mostly contacts epitope residues **shared** with PD-L2 may bind
PD-L2 too, which is off-target; residues that **differ** are where selectivity
can be built. [`scripts/pdl2_selectivity.py`](scripts/pdl2_selectivity.py)
aligns the two ligands and classifies the 18 epitope residues as conserved or
substituted.

**Run on 2026-12-17, and the answer is unfavourable.** Of the 18 epitope
residues, 9 are conserved with PD-L2 and 9 are substituted — but **two of the
four designated hotspots (A121, A123) are residues PD-L2 shares**, and the
residue the designs contact most (A121, 40/50) is one of them. Conversely the
most selectivity-bearing position (A56, Y→A, the only negative BLOSUM62 score
in the set) is the least-contacted hotspot at 12/50.

| hotspot | PD-L1 → PD-L2 | BLOSUM62 | class | coverage |
|---|---|---:|---|---:|
| A56 | Y → A | **−2** | substituted → selectivity | **12/50** |
| A115 | M → I | 1 | substituted → selectivity | 27/50 |
| **A121** | **A → A** | 4 | **conserved → cross-reactivity risk** | **40/50** |
| **A123** | **Y → Y** | 7 | **conserved → cross-reactivity risk** | 26/50 |

Across all contacts, 53.3% land on conserved residues; the per-design
substituted-residue fraction has a median of **0.500**. **The designs are
not selective** — the distribution is close to chance, with no sign of having
been designed toward selectivity. Which is expected: selectivity was never in
the design objective, and PD-L2 was not consulted when the hotspots were
chosen.

This does not overturn H2b. "Did it go to the named site?" and "was that a
good site?" are different questions, and this repository answered the first.
Sequence alignment is a first approximation; superposing the two crystal
structures would be more accurate and needs a PD-L2 structure. PD-L2 binding
itself was not measured — contacting a conserved residue is not a
demonstration of cross-reactivity.

---

## Hypotheses and results

All criteria were written down in [`preregistration.md`](preregistration.md)
before anything was run.

| Hypothesis | Question | Measured on | Criterion | Result |
|---|---|---|---|---|
| **H2a** | Did the binder land on the named patch? | backbones as RFdiffusion produced them | CA–CA 8 Å, ≥2 of the 4 named residues | 76% vs 82% = **0.93×**, fails |
| **H2b** | Same question | complexes re-predicted by ProteinMPNN + AF2 | heavy-atom 4.5 Å, same ≥2 rule | 48% vs 4% = **12.0×**, passes |
| **H1** | Is the interface any good? | same re-predicted complexes | median `dG_separated` | −1.77 vs −0.01 REU, inside the ±1.7 precision, unreadable |

H2a and H2b ask the same question of two different structures. Both were
pre-registered. Heavy-atom 4.5 Å was the original criterion; RFdiffusion
output has no side chains, so CA–CA 8 Å was added as the backbone-only
substitute and the original was kept for "once side chains exist".

---

## Findings

### 1. Hotspot targeting works, but the generator's own output cannot show it

RFdiffusion puts the binder on whichever patch you name, and it does so
equally well for both patches (76% and 82%). The difference only appears after
an independent model re-predicts the complex: 12.0× on the pre-registered
heavy-atom criterion.

### 2. Interface quality points the same way, though the pre-registered statistic cannot see it

The median difference is 1.76 REU against a measurement precision of ±1.7 REU,
so it is not readable, and that is reported as-is. The distributions are not
close:

| | epitope | control |
|---|---|---|
| designs that formed an interface (`dSASA_int` > 500 Å²) | **24/50** | **1/50** |
| `dG_separated` < −10 REU | 17/50 | 1/50 |
| best `dG_separated` | −37.04 REU | −20.25 REU |

### 3. Position, size and energy point at the same designs

The eight best designs by energy are all from the epitope group, all contact
all four named residues, and all pass H2b. The one control design with good
energy, `pdl1_ctrl_12`, contacts **none** of its four named residues. It built
a reasonable interface somewhere else.

| hotspots contacted | designs | median `dG_separated` |
|---|---|---|
| 0 | 26 | −0.30 REU |
| 2 | 3 | +1.11 REU |
| 3 | 5 | −12.45 REU |
| **4** | **16** | **−19.91 REU** |

### 4. Overlap with the PD-1 interface — the question H2a did not ask

H2 counts contacts with the **four named hotspots**. Those four are a subset
of the 18-residue PD-1 interface, so passing H2 says nothing about how much of
the interface a binder actually covers — and blockade means sitting where PD-1
sits. [`scripts/epitope_overlap.py`](scripts/epitope_overlap.py) measures that
directly, on the same 100 RFdiffusion backbones and the same CA–CA 8 Å rule.

| | n | recall | precision | Jaccard | touches interface |
|---|---:|---:|---:|---:|---:|
| **epitope group** | 50 | **0.361** | **0.607** | 0.289 | **50/50 (100%)** |
| control group | 50 | 0.000 | 0.000 | 0.000 | 8/50 (16%) |

Three qualifications are needed to read this.

**100% vs 16% is partly by construction.** The epitope group's four named
hotspots are themselves interface residues, so touching any one of them
creates an intersection. The binary comparison carries little information; the
information is in *how much* is covered.

**Coverage is about a third.** Median recall 0.361, maximum 0.611. Only
**4 of 50** designs cover more than half the interface. A design that passes
H2b may still mask PD-1 binding only partially — actual blockade has to be
measured by competition, and this number is closer to a geometric upper bound.

**And it covers one side of the interface.** Per-residue coverage is strongly
uneven: A121 is contacted by 40/50 designs, A117 and A120 by 37/50 — while
**A23, A26 and A125 are contacted by none of the 100 structures.** The
designs concentrate on the C-terminal half.

---

## Figures

<table>
<tr>
<td width="50%"><img src="figures/fig2_top_design.png" alt="best epitope design"/></td>
<td width="50%"><img src="figures/fig3_control.png" alt="best control design"/></td>
</tr>
<tr>
<td><b>Best epitope design</b><br>
<code>dG_separated</code> −37.04 REU · 4/4 hotspots · H2b passes</td>
<td><b>Best control design</b><br>
<code>dG_separated</code> −20.25 REU · <b>0/4</b> hotspots · H2b fails</td>
</tr>
</table>

Grey is the PD-L1 surface, orange is the designed binder, pale cyan is native
PD-1. Red marks the four epitope hotspots, blue the four control hotspots.
Both panels use the same scale and place the target in the same position, so
the only thing that differs is where the binder sits.

Figures are generated from the data by
[`scripts/07_render.py`](scripts/07_render.py); the `.pml` files it writes are
committed so the camera and selections can be checked.

---

## Design

| | epitope group | control group |
|---|---|---|
| hotspots | A56 Tyr, A115 Met, A121 Ala, A123 Tyr | A32 Tyr, A106 Leu, A109 Ala, A132 Ala |
| what it is | the PD-1 binding site | a non-epitope surface |
| hydrophobic | 4/4 | 4/4 |
| aromatic | 2 | 1 |
| backbones | 50 | 50 |

The control is the point of the experiment. A binder can land on a patch by
chance, and without ruling that out "I named it and it went there" means
nothing. Hydrophobicity was matched 4/4 so that a control failure could not be
explained by "polar surfaces are harder to bind". Aromatic count could not be
matched, and that is recorded as a limitation.

Target is PD-L1 chain A of PDB **4ZQK** (residues 18–132). Backbones were
generated with RFdiffusion (T=50, binder 70–100 aa), sequences with
ProteinMPNN, complexes re-predicted with AF2 initial guess, and interfaces
scored with PyRosetta.

---

## Where the thresholds come from

Four pre-registered cutoffs, their basis, and whether the conclusions depend
on them.

### Heavy-atom 4.5 Å (H2b)

| interaction | distance |
|---|---|
| van der Waals contact (C···C) | radii sum 1.7 + 1.7 = **3.4 Å** |
| hydrogen bond (N/O···N/O) | **2.8–3.2 Å** |
| coordinate-error margin | crystal ~0.2 Å, predicted ~1 Å |

4.5 Å covers vdW contact and hydrogen bonding while absorbing the coordinate
error of a predicted structure, and sits in the middle of the 4–5 Å range
conventional in interface analysis.

**This is a convention, not a derivation.** There is no basis for saying 4.0
or 5.0 is wrong. Pre-registration buys exactly one thing — **the value was
not adjusted after seeing the results** — and not that the value is correct.

### CA–CA 8.0 Å (H2a)

RFdiffusion output has no side chains, so heavy-atom contact is undefined.
8 Å between Cα atoms is the conventional surrogate for "close enough that side
chains could touch."

This criterion **was tested for sensitivity**
(finding 13 in [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md)).

| CA–CA cutoff | epitope | control | ratio | Fisher p |
|---:|---:|---:|---:|---:|
| 6.0 Å | 0/50 | 0/50 | — | 1 |
| 7.0 Å | 9/50 | 19/50 | 0.47× | **0.044** (control ahead) |
| **8.0 Å** | **38/50** | **41/50** | **0.93×** | **0.624** |
| 9.0 Å | 47/50 | 44/50 | 1.07× | 0.487 |
| 10.0 Å | 49/50 | 46/50 | 1.07× | 0.362 |
| 12.0 Å | 50/50 | 50/50 | 1.00× | 1 |

Both groups are at zero by 6 Å and saturated by 12 Å, so the dynamic range of
the CA–CA distance lies between them and 8 Å is its midpoint. And **at no
cutoff does the epitope group lead** — at 7 Å the control is significantly
ahead. The H2a failure is therefore not an artefact of threshold choice.

**The heavy-atom criterion could not be swept the same way**, because only two
AF2 complexes are committed (see [`outputs/README.md`](outputs/README.md)). So
for H2b **no claim of cutoff-independence is made.**

### At least 2 of 4 hotspots

One contact would admit incidental touches; four would measure interface size
rather than placement. Two is the minimum condition for "spanning the patch."
This criterion was not swept — it is a one-line change to `MIN_HITS` in
[`scripts/robustness.py`](scripts/robustness.py).

### dSASA_int > 500 Å²

A typical protein–protein interface buries 1,200–2,000 Å² in total. 500 Å² is
a lenient floor for "an interface formed at all", chosen **deliberately
generous** — a control that fails 49/50 against a lenient bar means something.

---

## Only instruments whose positive control passes

One metric was dropped in this repository. Here is the basis for that.

`pae_interaction` is AF2's own estimate of the error in its interface
placement. Running **native PD-1** through the identical pipeline as a positive
control returned 26.06, which does not clear the pre-registered threshold.
PD-1/PD-L1 is a complex whose existence is settled by a 2.45 Å crystal
structure (4ZQK).

**So the instrument failed, not the designs.** A tool that does not work on a
known positive cannot adjudicate unknowns.

What makes this different from dropping an axis because the answer was
unwelcome is one thing — **the condition for dropping it was written first.**
`preregistration.md` stated, before execution, that if the positive control
fails its threshold the metric is reported as a measurement failure and
`dG_separated` is promoted in its place. Written afterwards, discarding an
axis would be unfalsifiable.

The replacement passes the same test: **native ranks first overall at
−49.6 REU.** What separated the two metrics was not performance but whether
the positive control cleared.

The values are reported rather than hidden, and labelled as a measurement
failure so a reader can judge for themselves — but they support no claim.

---

## What this work does not claim

1. **No experimental validation.** Everything here is in silico.
2. **Binding is not demonstrated.** `dG_separated` is a computed score in
   Rosetta Energy Units, not an affinity, and its absolute value cannot be
   read as one.
3. **n = 50 per group.** The RFdiffusion paper generates thousands. At this
   size the claim is about the difference between two batches, not about
   having found a good binder.
4. **The two patches are not perfectly matched.** Aromatic residues are 2
   against 1, so a wider interface in the epitope group could come from the
   extra aromatic rather than from the epitope itself.
5. **`pae_interaction` is uncalibrated here.** Its positive control, native
   PD-1, scored 26.06 and failed, so the metric was reported as a measurement
   failure and `dG_separated` was promoted in its place, exactly as the
   pre-registration specified for that case.
6. **The pre-registration chose a statistic that cannot see the result.** It
   asked for a median comparison, but the difference between the groups lives
   in the tail. The median is reported anyway and the tail statistics are
   labelled post hoc throughout.
7. **The three axes are not independent.** Hotspot contacts, interface area
   and interface energy are all computed from the same AF2 structure.
8. **Blockade is geometric here, not functional.** Interface overlap is a
   necessary condition, not a sufficient one; competitive binding was not
   measured.
9. **PD-L2 cross-reactivity was measured, not predicted.** Sequence-level
   overlap says the designs are not selective, but PD-L2 binding itself was
   never assayed.
10. **Selectivity by sequence alignment is a first approximation.**
    Structural superposition would be more accurate.

The Korean README lists all twenty-two with the reasoning behind each.

---

## Reproducing

```bash
git clone https://github.com/OHfromH2O/pdl1-rfdiffusion-hotspots
cd pdl1-rfdiffusion-hotspots

python scripts/07_render.py                      # figures
python scripts/h1_join.py --csv h1_rosetta.csv \
    --sc outputs/h1_af2/epi_af2.sc outputs/h1_af2/ctrl_af2.sc \
    --out h1_joined.csv                          # joined metrics
python scripts/h2_hotspot_contacts.py --compare --out h2_contacts.csv
python scripts/epitope_overlap.py                # PD-1 interface overlap (finding 4)
```

Every number in the tables above comes from a committed CSV. The GPU stages
(RFdiffusion, then ProteinMPNN and AF2) are reproducible from the committed
backbones with [`notebooks/H1_dl_binder_design.ipynb`](notebooks/H1_dl_binder_design.ipynb);
see [`outputs/README.md`](outputs/README.md) for what is and is not committed.

PyRosetta and PyMOL do not run on native Windows. Use WSL2 or Linux.

---

## Licence notice

Code and documents in this repository are mine. External tools keep their own
licences: RFdiffusion (BSD), ProteinMPNN (MIT), dl_binder_design (MIT),
AlphaFold2 code (Apache 2.0) and parameters (CC BY 4.0), structure 4ZQK from
the RCSB PDB.

**PyRosetta needs its own licence.** It is free for academics but you have to
obtain it yourself; mine does not transfer to readers. The results of those
stages are committed as CSVs, so the numbers can be checked without it.
