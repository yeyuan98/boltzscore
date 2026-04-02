from .liability import compute_liability_metrics
from .physical import count_noncovalents, get_delta_sasa, largest_hydrophobic_patch_area
from .sequence import calc_hydrophobicity, compute_aa_fractions


def score_design(atoms, design_sequence, modality="peptide", peptide_type="linear"):
    metrics = {}

    nc = count_noncovalents(atoms)
    metrics.update(nc)

    metrics["design_largest_hydrophobic_patch"] = largest_hydrophobic_patch_area(atoms)

    metrics["design_hydrophobicity"] = calc_hydrophobicity(design_sequence)

    metrics.update(compute_aa_fractions(design_sequence))

    metrics.update(compute_liability_metrics(design_sequence, modality, peptide_type))

    return metrics


def score_delta_sasa(atoms, atom_target_mask, atom_design_mask):
    delta, target_area, target_bound = get_delta_sasa(
        atoms, atom_target_mask, atom_design_mask
    )
    return {
        "delta_sasa": delta,
        "target_sasa_unbound": target_area,
        "target_sasa_bound": target_bound,
    }


def score_ss_fractions(backbone_coords):
    from .sequence import compute_ss_fractions

    return compute_ss_fractions(backbone_coords)
