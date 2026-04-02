import math

import numpy as np

from .constants import HYDROPHOBICITY_INFO, NN_PENALTY, STANDARD_AAS, _AA1TO3


def calc_base_h(seq):
    s = seq.upper()
    n = len(s)
    if n == 0:
        return 0.0
    H = 0.0

    for i, aa in enumerate(s):
        if aa not in HYDROPHOBICITY_INFO:
            raise ValueError(f"Unknown residue '{aa}' in '{seq}'")
        if i == 0:
            key = "Rc1"
        elif i == 1:
            key = "Rc2"
        elif i == n - 1:
            key = "Rn"
        elif i == n - 2:
            key = "Rn1"
        else:
            key = "Rc"
        H += HYDROPHOBICITY_INFO[aa][key]

    for i, aa in enumerate(s):
        if aa in ("H", "R", "K"):
            for j in (i - 1, i + 1):
                if 0 <= j < n and s[j] in NN_PENALTY:
                    H -= NN_PENALTY[s[j]]

    i = 0
    while i < n:
        if s[i] == "P":
            j = i
            while j < n and s[j] == "P":
                j += 1
            run = j - i
            if run >= 4:
                H -= 5.0
            elif run == 3:
                H -= 3.5
            elif run == 2:
                H -= 1.2
            i = j
        else:
            i += 1
    return H


def apply_length_weight(H, n):
    if n < 8:
        KL = 1.0 - 0.055 * (8 - n)
    elif n > 20:
        KL = 1.0 / (1.0 + 0.027 * (n - 20))
    else:
        KL = 1.0
    return H * KL


def overall_penalty(H):
    if H <= 20:
        return H
    if H <= 30:
        return H - 0.27 * (H - 18.0)
    if H <= 40:
        return H - 0.33 * (H - 18.0)
    if H <= 50:
        return H - 0.38 * (H - 18.0)
    return H - 0.447 * (H - 18.0)


def calc_hydrophobicity(seq):
    s = (seq or "").strip().upper()
    if not s or "X" in s:
        return float("nan")
    base = calc_base_h(s)
    base = apply_length_weight(base, len(s))
    return round(overall_penalty(base), 4)


def compute_aa_fractions(design_sequence):
    if not design_sequence:
        result = {}
        for aa in STANDARD_AAS:
            result[f"{_AA1TO3[aa]}_fraction"] = float("nan")
        result["UNK_fraction"] = float("nan")
        return result

    n = len(design_sequence)
    counts = {}
    for aa in STANDARD_AAS:
        counts[aa] = design_sequence.count(aa)
    counts["X"] = design_sequence.count("X")

    result = {}
    for aa in STANDARD_AAS:
        result[f"{_AA1TO3[aa]}_fraction"] = counts[aa] / n
    result["UNK_fraction"] = counts["X"] / n
    return result


def compute_ss_fractions(backbone_coords):
    import pydssp

    if len(backbone_coords) <= 5:
        return {"loop": float("nan"), "helix": float("nan"), "sheet": float("nan")}

    bb = np.asarray(backbone_coords, dtype=np.float32)
    if bb.ndim == 2:
        bb = bb.reshape(-1, 4, 3)

    dssp = pydssp.assign(bb, out_type="index")
    dssp = np.asarray(dssp)

    return {
        "loop": float(np.mean(dssp == 0)),
        "helix": float(np.mean(dssp == 1)),
        "sheet": float(np.mean(dssp == 2)),
    }
