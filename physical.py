import warnings

import biotite.structure as bs
import biotite.structure.info as bs_info
import biotite.structure.sasa as bs_sasa
import hydride
import numpy as np
from scipy.spatial.distance import cdist
from sklearn.cluster import DBSCAN

from .constants import (
    DEFAULT_VDW_RADIUS,
    FORMAL_CHARGES,
    HYDROPHOBIC_RESIDUES,
    SASA_POINT_NUMBER,
    SASA_PROBE_RADIUS,
)


def _radius(res_name, atom_name, element):
    if element.upper() == "H":
        return 1.2
    try:
        r = bs_info.vdw_radius_protor(res_name, atom_name)
        if r is not None:
            return r
    except (KeyError, ValueError):
        pass
    r = bs_info.vdw_radius_single(element)
    return r if r is not None else DEFAULT_VDW_RADIUS


def _compute_radii(atoms):
    res_names = [
        r.decode().strip() if isinstance(r, bytes) else str(r).strip()
        for r in atoms.res_name
    ]
    atom_names = [
        a.decode().strip() if isinstance(a, bytes) else str(a).strip()
        for a in atoms.atom_name
    ]
    elements = [e.decode() if isinstance(e, bytes) else str(e) for e in atoms.element]
    return np.array(
        [_radius(rn, an, el) for rn, an, el in zip(res_names, atom_names, elements)],
        dtype=float,
    )


def prepare_atoms(atoms):
    need_bonds = atoms.bonds is None
    need_charge = "charge" not in atoms.get_annotation_categories()
    if need_bonds or need_charge:
        atoms = atoms.copy()
    if need_bonds:
        atoms.bonds = bs.connect_via_residue_names(atoms)
    if need_charge:
        atoms.add_annotation("charge", int)
        atoms.charge[:] = 0
        for res_name, atom_charges in FORMAL_CHARGES.items():
            res_mask = atoms.res_name == res_name
            if not res_mask.any():
                continue
            for atom_name, charge in atom_charges.items():
                atom_mask = res_mask & (atoms.atom_name == atom_name)
                atoms.charge[atom_mask] = charge
    return atoms


def count_noncovalents(atoms):
    metrics = {}
    atoms = prepare_atoms(atoms)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        biotite_array, _ = hydride.add_hydrogen(atoms)
        hbond = bs.hbond(biotite_array)

    donor_idxs, acceptor_idxs = hbond[:, 0], hbond[:, 2]
    donor_design_hbonds = int(
        (
            biotite_array.is_design[donor_idxs]
            & ~biotite_array.is_chain_design[acceptor_idxs]
        ).sum()
    )
    acceptor_design_hbonds = int(
        (
            ~biotite_array.is_chain_design[donor_idxs]
            & biotite_array.is_design[acceptor_idxs]
        ).sum()
    )
    metrics["plip_hbonds"] = donor_design_hbonds + acceptor_design_hbonds

    pos_atoms = biotite_array[biotite_array.charge > 0]
    neg_atoms = biotite_array[biotite_array.charge < 0]
    if len(neg_atoms) > 0 and len(pos_atoms) > 0:
        pos_neg_distances = cdist(pos_atoms.coord, neg_atoms.coord)
        pos_idxs, neg_idxs = np.where(
            (pos_neg_distances > 0.5) & (pos_neg_distances < 5.5)
        )
        pos_design_sb = int(
            (pos_atoms.is_design[pos_idxs] & ~neg_atoms.is_chain_design[neg_idxs]).sum()
        )
        neg_design_sb = int(
            (~pos_atoms.is_chain_design[pos_idxs] & neg_atoms.is_design[neg_idxs]).sum()
        )
        metrics["plip_saltbridge"] = pos_design_sb + neg_design_sb
    else:
        metrics["plip_saltbridge"] = 0
    return metrics


def largest_hydrophobic_patch_area(atoms, distance_cutoff=6.0):
    radii = _compute_radii(atoms)
    atom_sasa = bs_sasa(
        atoms,
        probe_radius=SASA_PROBE_RADIUS,
        point_number=SASA_POINT_NUMBER,
        vdw_radii=radii,
    )

    res_names = [
        r.decode().strip() if isinstance(r, bytes) else str(r).strip()
        for r in atoms.res_name
    ]
    atom_names = [
        a.decode().strip() if isinstance(a, bytes) else str(a).strip()
        for a in atoms.atom_name
    ]

    mask = (
        np.array([rn in HYDROPHOBIC_RESIDUES for rn in res_names])
        & np.char.startswith(atom_names, "C")
        & (atom_sasa > 0)
    )

    coords = atoms.coord[mask]
    sasa_vals = atom_sasa[mask]

    if len(coords) == 0:
        return 0.0

    clustering = DBSCAN(eps=distance_cutoff, min_samples=1).fit(coords)
    labels = clustering.labels_

    max_patch_area = 0.0
    for label in np.unique(labels):
        area = sasa_vals[labels == label].sum()
        max_patch_area = max(max_patch_area, area)

    return float(max_patch_area)


def get_delta_sasa(atoms, atom_target_mask, atom_design_mask):
    radii = _compute_radii(atoms)

    bound_mask = atom_design_mask | atom_target_mask
    atoms_bound = atoms[bound_mask]
    radii_bound = radii[bound_mask]

    area_bound = bs_sasa(
        atoms_bound,
        probe_radius=SASA_PROBE_RADIUS,
        point_number=SASA_POINT_NUMBER,
        vdw_radii=radii_bound,
    )

    target_in_bound = atom_target_mask[bound_mask]
    target_bound = area_bound[target_in_bound].sum()

    target_atoms = atoms[atom_target_mask]
    res_names = [
        r.decode().strip() if isinstance(r, bytes) else str(r).strip()
        for r in atoms.res_name
    ]
    atom_names = [
        a.decode().strip() if isinstance(a, bytes) else str(a).strip()
        for a in atoms.atom_name
    ]
    elements = [e.decode() if isinstance(e, bytes) else str(e) for e in atoms.element]

    target_res = [r for r, m in zip(res_names, atom_target_mask) if m]
    target_atm = [a for a, m in zip(atom_names, atom_target_mask) if m]
    target_elem = [e for e, m in zip(elements, atom_target_mask) if m]

    radii_target = np.array(
        [
            _radius(rn, an, el)
            for rn, an, el in zip(target_res, target_atm, target_elem)
        ],
        dtype=float,
    )
    target_area = bs_sasa(
        target_atoms,
        probe_radius=SASA_PROBE_RADIUS,
        point_number=SASA_POINT_NUMBER,
        vdw_radii=radii_target,
    )

    delta = target_area.sum() - target_bound
    return float(delta), float(target_area.sum()), float(target_bound)
