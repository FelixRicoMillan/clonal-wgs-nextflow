#!/usr/bin/env python3
"""Central configuration loader for clonal-wgs-pipeline.

All paths in config/databases.yaml are interpreted relative to the project root.
No user-specific absolute project paths are stored in the YAML.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any
import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_FILE = PROJECT_ROOT / "config" / "databases.yaml"


def _load() -> dict[str, Any]:
    if not CONFIG_FILE.is_file():
        raise FileNotFoundError(f"Database configuration not found: {CONFIG_FILE}")
    with CONFIG_FILE.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh) or {}
    if cfg.get("schema_version") != 1:
        raise ValueError(f"Unsupported databases.yaml schema_version: {cfg.get('schema_version')!r}")
    return cfg


CONFIG = _load()


def project_path(value: str | Path) -> Path:
    """Resolve a project-relative configured path; absolute paths pass through."""
    p = Path(value)
    return p if p.is_absolute() else (PROJECT_ROOT / p).resolve()


def get(*keys: str, default: Any = None) -> Any:
    cur: Any = CONFIG
    for key in keys:
        if not isinstance(cur, dict) or key not in cur:
            return default
        cur = cur[key]
    return cur


def path(*keys: str, required: bool = True) -> Path | None:
    value = get(*keys)
    if value is None:
        if required:
            raise KeyError("Missing configuration key: " + ".".join(keys))
        return None
    return project_path(value)


def require_dir(*keys: str) -> Path:
    p = path(*keys)
    assert p is not None
    if not p.is_dir():
        raise FileNotFoundError(f"Configured directory does not exist ({'.'.join(keys)}): {p}")
    return p


def require_file(*keys: str) -> Path:
    p = path(*keys)
    assert p is not None
    if not p.is_file():
        raise FileNotFoundError(f"Configured file does not exist ({'.'.join(keys)}): {p}")
    return p


if __name__ == "__main__":
    print(f"PROJECT_ROOT={PROJECT_ROOT}")
    print(f"CONFIG_FILE={CONFIG_FILE}")
    print(f"kraken2={require_dir('kraken2', 'database')}")
    print(f"mlst_species_map={require_file('mlst', 'species_map')}")
    print(f"krocus={require_dir('krocus', 'database_root')}")
    print(f"references={require_dir('references', 'root')}")
