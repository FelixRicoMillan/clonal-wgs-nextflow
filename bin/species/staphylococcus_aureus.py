"""Species-specific policy for Staphylococcus aureus."""

SPECIES = "Staphylococcus aureus"

def configuration():
    return {
        "species": SPECIES,
        "typing": {
            "allow_krocus": True,
            "preferred_mode": "assembly",
        },
        "ectyper": False,
        "kleborate": False,
        "kleborate_preset": None,
        "amrfinder_organism": "Staphylococcus_aureus",
        "methylation_motifs": None,
        "ont_artifacts": {
            "motifs": [],
        },
        "legacy_reference_candidates": [
            ("GCF_000013425.1", True, "NCTC 8325"),
            ("GCF_000013465.1", True, "USA300 FPR3757"),
            ("GCF_000011505.1", True, "MRSA252"),
            ("CP143800", True, "23MR1425 — White et al. (2024), ST97"),
        ],
    }


def interpret_typing(record, parse_mlst):
    mlst = parse_mlst(record.get('mlst_saureus_result') or record.get('mlst_result'))
    # spa/SCCmec typing is not implemented; do not infer it from MLST.
    return {'mlst': mlst, 'specific_typing': None}
