# ranking

Standalone design scoring metrics — a drop-in replacement for the non-model-dependent metrics from BoltzGen v0.3.1. Computes physical interactions, developability liability, and sequence composition on any protein structure with zero dependency on the `boltzgen` package or PyTorch.

## Quick Start

```bash
pip install biotite hydride scipy scikit-learn pydssp numpy
```

```python
from ranking import score_design, score_delta_sasa, score_ss_fractions
```

## Minimal Examples

### Sequence-only metrics (no structure needed)

```python
from ranking import calc_hydrophobicity, compute_aa_fractions, compute_liability_metrics

hydro = calc_hydrophobicity("ACDWEFGHIKLMNPQRSTVWY")
fracs = compute_aa_fractions("ACDWEFGHIKLMNPQRSTVWY")
liability = compute_liability_metrics("ACDWEFGHIKLMNPQRSTVWY", "peptide", "linear")

print(hydro)            # 37.6315
print(fracs["ALA_fraction"])  # 0.0476...
print(liability["liability_score"], liability["liability_violations_summary"])
```

### Full scoring with structure

```python
from biotite.structure.io import load_structure
import biotite.structure as bs
import numpy as np
from ranking import score_design

atoms = load_structure("design.cif")
n_atoms = len(atoms)

design_chain_ids = {"B"}
is_design = np.zeros(n_atoms, dtype=bool)
is_chain_design = np.zeros(n_atoms, dtype=bool)
for i in range(n_atoms):
    if atoms.chain_id[i] in design_chain_ids:
        is_chain_design[i] = True
        if not atoms.hetero[i]:
            is_design[i] = True
atoms.set_annotation("is_design", is_design)
atoms.set_annotation("is_chain_design", is_chain_design)

design_sequence = "ACDWEFGHIKLMNPQRSTVWY"
metrics = score_design(atoms, design_sequence, modality="peptide")
print(metrics["plip_hbonds"], metrics["design_hydrophobicity"], metrics["liability_score"])
```

### Delta-SASA

```python
import numpy as np
from ranking import score_delta_sasa

target_chain_ids = {"A"}
design_chain_ids = {"B"}

atom_target_mask = np.isin(atoms.chain_id, list(target_chain_ids))
atom_design_mask = np.isin(atoms.chain_id, list(design_chain_ids))

result = score_delta_sasa(atoms, atom_target_mask, atom_design_mask)
print(result["delta_sasa"])         # > 0 means surface buried upon binding
print(result["target_sasa_unbound"])
print(result["target_sasa_bound"])
```

### Secondary structure fractions

```python
from ranking import score_ss_fractions
import numpy as np

# backbone_coords: (N_residues, 4, 3) array of [N, CA, C, O] per residue
bb = extract_backbone(atoms, design_mask)  # caller extracts
result = score_ss_fractions(bb)
print(result)  # {"loop": 0.4, "helix": 0.3, "sheet": 0.3}
```

---

## API Reference

### `score` — Unified Entry Points

| Function | Returns |
|---|---|
| `score_design(atoms, design_sequence, modality="peptide", peptide_type="linear")` | `dict` — all metrics combined |
| `score_delta_sasa(atoms, atom_target_mask, atom_design_mask)` | `dict` — `delta_sasa`, `target_sasa_unbound`, `target_sasa_bound` |
| `score_ss_fractions(backbone_coords)` | `dict` — `loop`, `helix`, `sheet` (floats, sum to 1.0) |

**`score_design` output keys:**

- `plip_hbonds`, `plip_saltbridge` (int) — interfacial noncovalent contacts
- `design_largest_hydrophobic_patch` (float) — max DBSCAN cluster SASA
- `design_hydrophobicity` (float) — HIC retention score, `NaN` if sequence has `X`
- `{AAA}_fraction` (float) — per-residue fraction, 3-letter keys e.g. `ALA_fraction`, `UNK_fraction`
- `liability_score` (int), `liability_num_violations` (int)
- `liability_{high|medium|low}_severity_violations` (int)
- `liability_{MotifName}_count`, `_position`, `_length`, `_severity`, `_details`, `_positions`, `_num_positions`, `_global_details`, `_avg_severity`
- `liability_violations_summary` (str)

---

### `physical` — Structure-Based Metrics

All functions accept a `biotite.structure.AtomArray` with two boolean annotations:

- **`is_design`** — atom belongs to a designed, resolved residue
- **`is_chain_design`** — atom belongs to any residue on a designed chain (including non-designed scaffold)

| Function | Signature | Returns |
|---|---|---|
| `count_noncovalents` | `(atoms) -> dict` | `{"plip_hbonds": int, "plip_saltbridge": int}` |
| `prepare_atoms` | `(atoms) -> AtomArray` | Ensures `bonds` and `charge` annotations are present; copies only if needed |
| `largest_hydrophobic_patch_area` | `(atoms, distance_cutoff=6.0) -> float` | Max hydrophobic cluster SASA; 0.0 if none |
| `get_delta_sasa` | `(atoms, atom_target_mask, atom_design_mask) -> tuple[float, float, float]` | `(delta, unbound_sasa, bound_sasa)` |

**Salt bridge detection** uses per-atom formal charges from `constants.FORMAL_CHARGES` (ASP OD2: -1, GLU OE2: -1, LYS NZ: +1, ARG NH2: +1). Set charges on the AtomArray before calling, or ensure residue/atom names match standard nomenclature so `biotite` assigns them automatically.

**Distance thresholds:**
- H-bonds: Baker-Hubbard via `biotite.structure.hbond` (cutoff 2.5 A, angle 120 deg)
- Salt bridges: 0.5–5.5 A between charged atoms
- Hydrophobic patches: DBSCAN with `eps=6.0`, carbon atoms on hydrophobic residues with SASA > 0
- SASA: Shrake-Rupley with probe radius 1.4 A, 960 points/sphere

---

### `sequence` — Sequence Composition

| Function | Signature | Returns |
|---|---|---|
| `calc_hydrophobicity` | `(seq: str) -> float` | HIC score (NaN if empty or has X) |
| `calc_base_h` | `(seq: str) -> float` | Raw position-weighted sum before length/saturation adjustments |
| `apply_length_weight` | `(H: float, n: int) -> float` | Length-adjusted H |
| `overall_penalty` | `(H: float) -> float` | Saturation-adjusted H |
| `compute_aa_fractions` | `(design_sequence: str) -> dict[str, float]` | 3-letter keys: `ALA_fraction`, …, `UNK_fraction` |
| `compute_ss_fractions` | `(backbone_coords: ndarray) -> dict[str, float]` | `loop`, `helix`, `sheet`; NaN if < 6 residues |

**`compute_ss_fractions` input**: `numpy.ndarray` of shape `(N_residues, 4, 3)` — backbone atoms (N, CA, C, O) per residue. Uses `pydssp.assign(bb, out_type="index")`: 0=loop, 1=helix, 2=sheet.

**Hydrophobicity algorithm** (Thermofisher-like HIC retention, 5 steps):

1. Position-dependent coefficient sum over 19 AAs (Rc1/Rc2/Rc/Rn1/Rn)
2. Nearest-neighbor penalties around H/R/K (L: 0.30, V: 0.20, W/I: 0.15, F: 0.10, Y: 0.05)
3. Proline run penalties (>=4: -5.0, ==3: -3.5, ==2: -1.2)
4. Length weighting: n<8 penalized, n>20 diminished
5. Saturation penalty for H>20

---

### `liability` — Developability Scoring

| Function | Signature | Returns |
|---|---|---|
| `get_motif_set` | `(modality, peptide_type="linear") -> dict[str, Pattern]` | Motif name to compiled regex |
| `severity_score` | `(name: str) -> int` | Lookup, fallback 5 |
| `compute_liability_scores` | `(sequences: list[str], modality, peptide_type) -> dict` | `{seq: {"score": int, "violations": list[dict]}}` |
| `compute_liability_metrics` | `(sequence, modality, peptide_type) -> dict` | Flat metrics dict with per-motif details |

**Modality-specific behavior:**

| Check | Antibody | Peptide (linear) | Peptide (cyclic) |
|---|---|---|---|
| Motif scanning | 15 motifs | 8 motifs | 6 motifs (no NTCycl, DPP4) |
| Unpaired Cys | Pair-adjacent (gap 1-2), flag unpaired | Odd count -> flag all | Odd internal count -> flag internal |
| High net charge | (K+R)-(D+E) > 1 | — | — |
| Low hydrophilic | — | — | < 40% D,E,K,R,H,N,Q,S,T |
| Consec identical | — | — | Any run > 1 |
| Long hydrophobic | — | — | > 4 consecutive FILVWY |

**Severity tiers:** High (>= 10): UnpairedCys, DeAmdH, FragH, Isom, TrpOx, IntBind, AspBridge, AspCleave, ProtTryp. Medium (5–9): DeAmdM, FragM, DPP4, LowHydrophilic, ConsecIdentical, LongHydrophobic, + default. Low (1): DeAmdL.

---

### `constants` — Data Tables

| Variable | Description |
|---|---|
| `HYDROPHOBICITY_INFO` | `dict[str, dict[str, float]]` — 19 AAs x 5 position keys (Rc, Rc1, Rc2, Rn, Rn1) |
| `NN_PENALTY` | `dict[str, float]` — 6 hydrophobic neighbor penalties |
| `LIABILITY_SEVERITY` | `dict[str, int]` — motif severity scores |
| `DEFAULT_SEVERITY` | `int` = 5 |
| `ANTIBODY_MOTIFS` | `dict[str, Pattern]` — 15 compiled regexes |
| `PEPTINE_MOTIFS_LINEAR` | `dict[str, Pattern]` — 8 compiled regexes |
| `PEPTINE_MOTIFS_CYCLIC` | `dict[str, Pattern]` — 6 compiled regexes |
| `HYDROPHOBIC_RESIDUES` | `set[str]` — 8 residue names (3-letter) |
| `HYDROPHOBIC_AAS` | `set[str]` — 6 single-letter codes |
| `HYDROPHILIC_AAS` | `set[str]` — 9 single-letter codes |
| `FORMAL_CHARGES` | `dict[str, dict[str, int]]` — ASP, GLU, LYS, ARG |
| `SASA_PROBE_RADIUS` | 1.4 |
| `SASA_POINT_NUMBER` | 960 |
| `DEFAULT_VDW_RADIUS` | 1.8 |

---

## Dependencies

| Package | Used in |
|---|---|
| `biotite` >= 1.6 | H-bonds, SASA, structure I/O, VdW radii |
| `hydride` >= 1.2 | Hydrogen addition for H-bond detection |
| `scipy` | Pairwise distances (salt bridges) |
| `scikit-learn` | DBSCAN clustering (hydrophobic patches) |
| `pydssp` >= 0.9 | Secondary structure assignment |
| `numpy` | Array operations |

## File Structure

```
ranking/
  __init__.py       Public API re-exports
  constants.py      All hardcoded tables and compiled regexes
  liability.py      Motif scanning and developability scoring
  sequence.py       AA fractions, hydrophobicity, SS fractions
  physical.py       H-bonds, salt bridges, delta-SASA, hydrophobic patches
  score.py          Unified entry points
  METHOD.md         Detailed methodology with source references
  IMPL-PLAN.md      Implementation plan and design decisions
```
