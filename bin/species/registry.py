"""Registry of species-specific modules.

Only exact, explicitly supported species are dispatched. Taxonomic spelling
normalization belongs to the MALDI/Bracken gate in clonal_wgs.py.
"""

from importlib import import_module

_MODULES = {
    "escherichia coli": "species.escherichia_coli",
    "klebsiella pneumoniae": "species.klebsiella_pneumoniae",
    "staphylococcus aureus": "species.staphylococcus_aureus",
}

def get_species_config(species):
    norm = " ".join((species or "").split()).casefold()
    module_name = _MODULES.get(norm)
    if not module_name:
        supported = ", ".join(sorted(_MODULES))
        raise ValueError(
            f"Especie sin módulo específico implementado: {species!r}. "
            f"Actualmente soportadas: {supported}"
        )
    module = import_module(module_name)
    cfg = module.configuration()
    if cfg.get("species", "").casefold() != norm:
        raise RuntimeError(
            f"Configuración incoherente en {module_name}: "
            f"{cfg.get('species')!r} != {species!r}"
        )
    return cfg

def supported_species():
    return tuple(sorted(_MODULES))

def parse_mlst_tsv(raw):
    """Parse the actual FILE/SCHEME/ST row from a flattened mlst TSV/log."""
    parts = [part.strip() for part in str(raw or '').split(' | ') if part.strip()]
    for i, part in enumerate(parts):
        # A generic result may prefix the header with '[scheme] '.
        header = part.split('\t')
        if header:
            header[0] = header[0].split('] ', 1)[-1]
        if not {'FILE', 'SCHEME', 'ST'}.issubset(set(header)):
            continue
        for candidate in parts[i + 1:]:
            fields = candidate.split('\t')
            if len(fields) < len(header):
                continue
            row = dict(zip(header, fields))
            st = row.get('ST', '').strip()
            if not st or st.upper() in {'-', 'NA', 'N/A', 'NONE', '?'}:
                return None
            return {
                'scheme': row.get('SCHEME', ''),
                'st': st,
                'status': row.get('STATUS', ''),
                'score': row.get('SCORE', ''),
                'alleles': row.get('ALLELES', ''),
            }
    return None


def get_species_typing(species, record):
    """Dispatch to the species policy, keeping report rendering species-neutral."""
    norm = ' '.join((species or '').split()).casefold()
    module_name = _MODULES.get(norm)
    if not module_name:
        return {'mlst': None, 'specific_typing': None}
    module = import_module(module_name)
    return module.interpret_typing(record, parse_mlst_tsv)
