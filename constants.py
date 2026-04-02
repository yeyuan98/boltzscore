import re
from collections import defaultdict


HYDROPHOBICITY_INFO = {
    "W": {"Rc": 12.25, "Rc1": 11.10, "Rc2": 11.80, "Rn": 12.25, "Rn1": 12.10},
    "F": {"Rc": 10.90, "Rc1": 7.50, "Rc2": 9.50, "Rn": 10.90, "Rn1": 10.30},
    "L": {"Rc": 9.30, "Rc1": 5.55, "Rc2": 7.40, "Rn": 9.30, "Rn1": 9.30},
    "I": {"Rc": 8.00, "Rc1": 5.20, "Rc2": 6.60, "Rn": 8.00, "Rn1": 7.70},
    "M": {"Rc": 6.20, "Rc1": 4.40, "Rc2": 5.70, "Rn": 6.20, "Rn1": 6.00},
    "V": {"Rc": 5.00, "Rc1": 2.90, "Rc2": 3.40, "Rn": 5.00, "Rn1": 4.20},
    "Y": {"Rc": 4.85, "Rc1": 3.70, "Rc2": 4.50, "Rn": 4.85, "Rn1": 4.40},
    "C": {"Rc": 0.45, "Rc1": 0.90, "Rc2": 0.20, "Rn": 0.45, "Rn1": -0.50},
    "P": {"Rc": 2.10, "Rc1": 2.10, "Rc2": 2.10, "Rn": 2.10, "Rn1": 2.10},
    "A": {"Rc": 1.10, "Rc1": 0.35, "Rc2": 0.50, "Rn": 1.10, "Rn1": -0.10},
    "E": {"Rc": 0.95, "Rc1": 1.00, "Rc2": 0.00, "Rn": 0.95, "Rn1": -0.10},
    "T": {"Rc": 0.65, "Rc1": 0.80, "Rc2": 0.60, "Rn": 0.65, "Rn1": 0.00},
    "D": {"Rc": 0.15, "Rc1": 0.50, "Rc2": 0.40, "Rn": 0.15, "Rn1": -0.50},
    "Q": {"Rc": -0.40, "Rc1": -0.70, "Rc2": -0.20, "Rn": -0.40, "Rn1": -1.10},
    "S": {"Rc": -0.15, "Rc1": 0.80, "Rc2": -0.10, "Rn": -0.15, "Rn1": -1.20},
    "G": {"Rc": -0.35, "Rc1": 0.20, "Rc2": 0.15, "Rn": -0.35, "Rn1": -0.70},
    "R": {"Rc": -1.40, "Rc1": 0.50, "Rc2": -1.10, "Rn": -1.30, "Rn1": -1.10},
    "N": {"Rc": -0.85, "Rc1": 0.20, "Rc2": -0.20, "Rn": -0.85, "Rn1": -1.10},
    "H": {"Rc": -1.45, "Rc1": -0.10, "Rc2": -0.20, "Rn": -1.45, "Rn1": -1.70},
    "K": {"Rc": -2.05, "Rc1": -0.60, "Rc2": -1.50, "Rn": -1.90, "Rn1": -1.45},
}

NN_PENALTY = {
    "L": 0.30,
    "V": 0.20,
    "W": 0.15,
    "I": 0.15,
    "F": 0.10,
    "Y": 0.05,
}

LIABILITY_SEVERITY = {
    "UnpairedCys": 10,
    "DeAmdH": 10,
    "FragH": 10,
    "Isom": 10,
    "TrpOx": 10,
    "IntBind": 10,
    "AspBridge": 10,
    "AspCleave": 10,
    "ProtTryp": 10,
    "DeAmdM": 5,
    "FragM": 5,
    "DPP4": 5,
    "LowHydrophilic": 7,
    "ConsecIdentical": 7,
    "LongHydrophobic": 7,
    "DeAmdL": 1,
}

DEFAULT_SEVERITY = 5

HYDROPHOBIC_RESIDUES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "PRO", "TRP"}

HYDROPHOBIC_AAS = {"F", "I", "L", "V", "W", "Y"}

HYDROPHILIC_AAS = {"D", "E", "K", "R", "H", "N", "Q", "S", "T"}

PEPTINE_MOTIFS_LINEAR = {
    "AspBridge": re.compile(r"N[GSQA]"),
    "AspCleave": re.compile(r"D[PGS]"),
    "NTCycl": re.compile(r"^[QN]"),
    "ProtTryp": re.compile(r"[KR](?=.)"),
    "DPP4": re.compile(r"^[PX]?[AP]"),
    "MetOx": re.compile(r"M"),
    "TrpOx": re.compile(r"W"),
    "HydroPatch": re.compile(r"[FILVWY]{3,}"),
}

PEPTINE_MOTIFS_CYCLIC = {
    k: v for k, v in PEPTINE_MOTIFS_LINEAR.items() if k not in ("NTCycl", "DPP4")
}

ANTIBODY_MOTIFS = {
    "DeAmdH": re.compile(r"N[GS]"),
    "DeAmdM": re.compile(r"N[AHNT]"),
    "DeAmdL": re.compile(r"[STK]N"),
    "Ngly": re.compile(r"N[^P][ST]"),
    "Isom": re.compile(r"D[DGHST]"),
    "Isomer": re.compile(r"DG|DS|DD"),
    "FragH": re.compile(r"DP"),
    "FragM": re.compile(r"TS"),
    "TrpOx": re.compile(r"W"),
    "MetOx": re.compile(r"M"),
    "Hydro": re.compile(r"NP"),
    "IntBind": re.compile(r"GPR|RGD|RYD|LDV|DGE|KGD|NGR"),
    "Polyreactive": re.compile(r"GGG|GG|RR|VG|VVV|WWW|YY|WxW"),
    "AggPatch": re.compile(r"FHW"),
    "ViscPatch": re.compile(r"HYF|HWH"),
}

_AA3TO1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLU": "E",
    "GLN": "Q",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "UNK": "X",
}

_AA1TO3 = {v: k for k, v in _AA3TO1.items()}

STANDARD_AAS = [_AA3TO1[k] for k in sorted(_AA3TO1.keys()) if k != "UNK"]

FORMAL_CHARGES = {
    "ASP": {"OD2": -1},
    "GLU": {"OE2": -1},
    "LYS": {"NZ": 1},
    "ARG": {"NH2": 1},
}

DEFAULT_VDW_RADIUS = 1.8

SASA_PROBE_RADIUS = 1.4

SASA_POINT_NUMBER = 960
