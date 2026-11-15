"""Species-specific policy for Escherichia coli."""

SPECIES = "Escherichia coli"

def configuration():
    return {
        "species": SPECIES,
        "typing": {
            "allow_krocus": True,
            "preferred_mode": "auto",
        },
        "ectyper": True,
        "kleborate": False,
        "kleborate_preset": None,
        "amrfinder_organism": "Escherichia",
        "methylation_motifs": "dam_dcm",
        "ont_artifacts": {
            "motifs": [
                {"name": "Dam", "pattern": r"GATC", "methylation_related": True},
                {"name": "Dcm", "pattern": r"CC[AT]GG", "methylation_related": True},
            ],
        },
        "legacy_reference_candidates": [
            ("GCF_000008865.2", True, "Sakai assembly (NC_002695.2)"),
            ("NC_002695.1", False, "Sakai chromosome v1 (Greig validation)"),
            ("U00096.3", False, "K-12 MG1655"),
            ("NC_004431.1", False, "CFT073"),
            ("CP009072", False, "ATCC 25922"),
        ],
    }


def interpret_typing(record, parse_mlst):
    mlst = parse_mlst(record.get('mlst_result'))
    specific = None
    if record.get('ectyper_status') == 'OK':
        import json
        data = None
        try:
            data = json.loads(record.get('ectyper_structured_json') or 'null')
        except (ValueError, TypeError):
            pass
        if isinstance(data, dict):
            o = data.get('serogroup') or data.get('O_type') or data.get('O')
            h = data.get('H_type') or data.get('H')
            serotype = data.get('serotype') or (f'{o}:{h}' if o and h else None)
            if serotype:
                specific = {'tool': 'ECTyper', 'result': str(serotype)}
        if not specific:
            import re
            raw = record.get('ectyper_result') or ''
            match = re.search(r'assembly\t([^\t|]+)\t[^\t|]*\t[^\t|]*\t[^\t|]*\t([^\t|]+)\t([^\t|]+)\t([^\t|]+)', raw)
            if match:
                specific = {'tool': 'ECTyper', 'result': match.group(4)}
            else:
                o = re.search(r"'serogroup':\s*'(O[^']+)'", raw)
                h = re.search(r"'serogroup':\s*'(H[^']+)'", raw)
                if o and h:
                    specific = {'tool': 'ECTyper', 'result': f'{o.group(1)}:{h.group(1)}'}
    return {'mlst': mlst, 'specific_typing': specific}
