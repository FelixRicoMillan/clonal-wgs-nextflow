"""Species-specific policy for Klebsiella pneumoniae."""

SPECIES = "Klebsiella pneumoniae"

def configuration():
    return {
        "species": SPECIES,
        "typing": {
            "allow_krocus": False,
            "preferred_mode": "assembly",
        },
        "ectyper": False,
        "kleborate": True,
        "kleborate_preset": "kpsc",
        "amrfinder_organism": "Klebsiella_pneumoniae",
        "methylation_motifs": None,
        "ont_artifacts": {
            "motifs": [
                {"name": "RACG_CGTY", "pattern": r"(?:[AG]ACG|CGT[CT])", "methylation_related": False},
            ],
        },
        "legacy_reference_candidates": [
            ("GCF_000009885.1", True, "NTUH-K2044"),
            ("GCF_000240185.1", True, "HS11286"),
            ("CP152564.1", False, "custom previous reference"),
        ],
    }


def interpret_typing(record, parse_mlst):
    mlst = parse_mlst(record.get('mlst_klebsiella_result') or record.get('mlst_result'))
    specific = None
    if record.get('kleborate_status') == 'OK':
        raw = record.get('kleborate_result') or ''
        parts = [p.strip() for p in raw.split(' | ') if p.strip()]
        for i, part in enumerate(parts):
            header = part.split('\t')
            if not {'strain', 'species', 'N50', 'ST'}.issubset(set(header)):
                continue
            for candidate in parts[i + 1:]:
                fields = candidate.split('\t')
                if len(fields) < len(header):
                    continue
                row = dict(zip(header, fields))
                st = row.get('ST', '').strip()
                if st and st.upper() not in {'-', 'NA', 'N/A', 'NONE'}:
                    specific = {'tool': 'Kleborate', 'result': st}
                break
            break
    return {'mlst': mlst, 'specific_typing': specific}
