#!/usr/bin/env python3
"""
Core LC-MS/MS Metabolomics Pipeline Engine
==========================================
Supports:
  - Waters Q-TOF (.raw/ directories) with automatic Leucine Enkephalin LockMass filtering
  - Thermo Fisher Orbitrap / Q Exactive (.raw single files), including polarity-switching
    Full MS / dd-MS2 acquisitions
  - Pre-converted centroided .mzML files
  - Reference spectral libraries in .mgf (GNPS2) and .msp (MassBank / MoNA) formats
"""

from __future__ import annotations

import argparse
import base64
import bisect
import copy
import csv
import dataclasses
import html
import logging
import math
import os
import platform
import re
import shutil
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

try:
    import yaml  # type: ignore
except ImportError:
    yaml = None

try:
    import numpy as np  # type: ignore
except ImportError:
    np = None

try:
    import matplotlib  # type: ignore

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # type: ignore
except ImportError:
    plt = None

try:
    from matchms import Spectrum as MatchMSSpectrum  # type: ignore
    from matchms.similarity import CosineGreedy, ModifiedCosine  # type: ignore

    HAS_MATCHMS = True
except ImportError:
    HAS_MATCHMS = False


LOG = logging.getLogger("plant_ms")

# PSI-MS / UO ontology accession constants for mzML parsing
MS_MS_LEVEL = "MS:1000511"
MS_POS_SCAN = "MS:1000130"
MS_NEG_SCAN = "MS:1000129"
MS_SCAN_START_TIME = "MS:1000016"
MS_FILTER_STRING = "MS:1000512"
MS_SELECTED_ION_MZ = "MS:1000744"
MS_ISOLATION_TARGET_MZ = "MS:1000827"
MS_PEAK_INTENSITY = "MS:1000042"
MS_CHARGE_STATE = "MS:1000041"
MS_COLLISION_ENERGY = "MS:1000045"
MS_BASE_PEAK_INT = "MS:1000505"
MS_TIC = "MS:1000285"
MS_FLOAT_32 = "MS:1000521"
MS_FLOAT_64 = "MS:1000523"
MS_ZLIB = "MS:1000574"
MS_MZ_ARRAY = "MS:1000514"
MS_INTENSITY_ARRAY = "MS:1000515"
UO_MINUTE = "UO:0000031"

SEASON_MAP = {
    "s": "Spring",
    "su": "Summer",
    "a": "Autumn",
    "w": "Winter",
    "e": "Extract",
}

DEFAULT_CONFIG: Dict[str, Any] = {
    "paths": {
        "raw_dirs": ["data/raw"],
        "scan_recursive": True,
        "blanks_dir": "data/blanks",
        "mzml_dir": "data/mzml",
        "reference_library": "libraries",
        "results_dir": "results",
    },
    "conversion": {
        "backend": "auto",
        "reuse_existing_mzml": True,
        "peak_picking": True,
        "msconvert_bin": "",
        "thermorawfileparser_bin": "",
        "docker_thermo_image": "quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1",
        "docker_pwiz_image": "chambm/pwiz-skyline-i-agree-to-the-vendor-licenses:latest",
    },
    "acquisition": {
        "mode": "dda",
        "polarity": "both",
    },
    "waters_lockmass": {
        "enabled": True,
        "positive_mz": 556.2771,
        "negative_mz": 554.2615,
        "mz_tolerance_da": 0.02,
        "strip_lockmass_function": True,
    },
    "blank_subtraction": {
        "enabled": True,
        "mz_tolerance_da": 0.015,
        "rt_tolerance_sec": 30.0,
        "sample_to_blank_fold_change": 5.0,
    },
    "preprocessing": {
        "min_rt_sec": 0.0,
        "max_rt_sec": None,
        "min_fragment_mz": 50.0,
        "max_fragment_mz": 1500.0,
        "min_relative_intensity": 0.01,
        "min_peaks": 3,
        "min_precursor_intensity": 0.0,
        "remove_precursor_peak": False,
        "remove_precursor_tolerance_da": 0.05,
        "deduplicate_features": True,
        "dedup_mz_tolerance_da": 0.01,
        "dedup_rt_tolerance_sec": 20.0,
    },
    "matching": {
        "metric": "modified_cosine",
        "fragment_mz_tolerance_da": 0.02,
        "precursor_mz_tolerance_ppm": 15.0,
        "min_cosine_score": 0.70,
        "min_matched_peaks": 4,
        "require_same_polarity": True,
        "top_n_hits": 3,
        "max_mirror_plots": 50,
    },
}


# ---------------------------------------------------------------------------
# Data models
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class SampleRecord:
    sample_id: str
    raw_path: Optional[Path]
    mzml_path: Optional[Path]
    vendor: str  # "waters_dir" | "thermo_file" | "mzml_only" | "unknown_raw"
    is_blank: bool = False
    family: str = ""
    genus: str = ""
    species: str = ""
    sample_code: str = ""
    date_code: str = ""
    season: str = ""


@dataclasses.dataclass
class MS2Spectrum:
    feature_id: str
    sample_id: str
    scan_id: str
    polarity: str  # "positive" | "negative" | "unknown"
    precursor_mz: float
    rt_sec: float
    precursor_intensity: float
    tic: float
    charge: int
    collision_energy: Optional[float]
    filter_string: str
    mzs: List[float]
    intensities: List[float]
    merged_scans: int = 1
    is_blank_flagged: bool = False
    family: str = ""
    genus: str = ""
    species: str = ""
    sample_code: str = ""
    season: str = ""


@dataclasses.dataclass
class LibrarySpectrum:
    spectrum_id: str
    name: str
    polarity: str  # "positive" | "negative" | "unknown"
    precursor_mz: float
    adduct: str
    formula: str
    inchikey: str
    smiles: str
    mzs: List[float]
    intensities: List[float]
    source_file: str = ""
    raw_metadata: Dict[str, str] = dataclasses.field(default_factory=dict)


@dataclasses.dataclass
class MatchHit:
    feature_id: str
    sample_id: str
    family: str
    genus: str
    species: str
    sample_code: str
    season: str
    polarity: str
    query_precursor_mz: float
    rt_sec: float
    precursor_intensity: float
    library_id: str
    compound_name: str
    adduct: str
    formula: str
    inchikey: str
    smiles: str
    library_precursor_mz: float
    precursor_ppm_error: float
    cosine_score: float
    matched_peaks: int
    rank: int
    library_source: str = ""


@dataclasses.dataclass
class PipelineResult:
    summary: Dict[str, Any]
    samples: List[SampleRecord]
    hits: List[MatchHit]
    features: List[MS2Spectrum]
    query_by_id: Dict[str, MS2Spectrum]
    lib_by_id: Dict[str, LibrarySpectrum]
    output_files: Dict[str, str]


# ---------------------------------------------------------------------------
# Environment & Configuration Helpers
# ---------------------------------------------------------------------------

def _which(explicit: str, candidates: Sequence[str]) -> Optional[str]:
    if explicit and Path(explicit).exists():
        return explicit
    for c in candidates:
        found = shutil.which(c)
        if found:
            return found
    return None


def _docker_available() -> bool:
    docker = shutil.which("docker")
    if not docker:
        return False
    try:
        res = subprocess.run(
            [docker, "info"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            timeout=4,
            check=False,
        )
        return res.returncode == 0
    except Exception:
        return False


def detect_environment() -> Dict[str, Any]:
    """Report available scientific dependencies and vendor raw converters."""
    return {
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}",
        "has_matchms": bool(HAS_MATCHMS and np is not None),
        "has_matplotlib": plt is not None,
        "has_yaml": yaml is not None,
        "thermorawfileparser": _which(
            "", ["ThermoRawFileParser", "ThermoRawFileParser.sh", "thermorawfileparser"]
        )
        is not None,
        "msconvert": _which("", ["msconvert", "msconvert.exe"]) is not None,
        "docker_running": _docker_available(),
    }


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def _parse_scalar(val: str) -> Any:
    v = val.strip()
    if not v or v.lower() in ("null", "none", "~"):
        return None
    if v.lower() == "true":
        return True
    if v.lower() == "false":
        return False
    if (v.startswith('"') and v.endswith('"')) or (v.startswith("'") and v.endswith("'")):
        return v[1:-1]
    try:
        if "." in v or "e" in v.lower():
            return float(v)
        return int(v)
    except ValueError:
        return v


def _fallback_load_yaml(text: str) -> Dict[str, Any]:
    root: Dict[str, Any] = {}
    current_section: Optional[str] = None
    current_list_key: Optional[str] = None

    for raw_line in text.splitlines():
        in_quote = None
        cleaned_chars = []
        for ch in raw_line:
            if ch in ('"', "'"):
                if in_quote is None:
                    in_quote = ch
                elif in_quote == ch:
                    in_quote = None
            if ch == "#" and in_quote is None:
                break
            cleaned_chars.append(ch)
        line = "".join(cleaned_chars).rstrip()
        if not line.strip():
            continue

        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()

        if indent == 0 and stripped.endswith(":"):
            current_section = stripped[:-1].strip()
            root[current_section] = {}
            current_list_key = None
        elif indent > 0 and stripped.startswith("- ") and current_section and current_list_key:
            root[current_section][current_list_key].append(_parse_scalar(stripped[2:]))
        elif ":" in stripped:
            key, val = stripped.split(":", 1)
            key = key.strip()
            val = val.strip()
            if indent == 0:
                root[key] = _parse_scalar(val)
                current_section = None
                current_list_key = None
            elif current_section is not None:
                if val == "":
                    root[current_section][key] = []
                    current_list_key = key
                else:
                    root[current_section][key] = _parse_scalar(val)
                    current_list_key = None
    return root


def load_config(config_path: Optional[Path]) -> Dict[str, Any]:
    if config_path is None or not config_path.is_file():
        return copy.deepcopy(DEFAULT_CONFIG)
    text = config_path.read_text(encoding="utf-8")
    parsed = yaml.safe_load(text) if yaml is not None else _fallback_load_yaml(text)
    return _deep_merge(DEFAULT_CONFIG, parsed or {})


def resolve_path(base_dir: Path, raw: str) -> Path:
    p = Path(raw).expanduser()
    return p if p.is_absolute() else (base_dir / p).resolve()


# ---------------------------------------------------------------------------
# Stage 1: Sample & Blank Discovery (Waters .raw/ dirs + Thermo .raw + .mzML)
# ---------------------------------------------------------------------------

def detect_raw_vendor(path: Path) -> str:
    if path.is_dir():
        return "waters_dir"
    if path.is_file():
        try:
            with path.open("rb") as fh:
                hdr = fh.read(64)
            if b"F\x00i\x00n\x00n\x00i\x00g\x00a\x00n" in hdr:
                return "thermo_file"
        except OSError:
            pass
        return "unknown_raw"
    return "unknown_raw"


def parse_taxonomy_and_filename(path: Path, base_dir: Path) -> Dict[str, str]:
    info = {
        "family": "",
        "genus": "",
        "species": "",
        "sample_code": "",
        "date_code": "",
        "season": "",
    }
    try:
        rel_parts = path.relative_to(base_dir).parts[:-1]
    except ValueError:
        rel_parts = ()

    if len(rel_parts) >= 4:
        info["family"] = rel_parts[0].strip()
        info["genus"] = rel_parts[1].strip()
        info["species"] = rel_parts[2].strip()
        info["sample_code"] = rel_parts[3].strip()
    elif len(rel_parts) == 3:
        info["family"] = rel_parts[0].strip()
        info["genus"] = rel_parts[1].strip()
        info["species"] = rel_parts[2].strip()
    elif len(rel_parts) == 2:
        info["family"] = rel_parts[0].strip()
        info["species"] = rel_parts[1].strip()
    elif len(rel_parts) == 1:
        info["sample_code"] = rel_parts[0].strip()

    stem = path.stem
    m = re.match(r"^(\d{8})[_\-]([A-Za-z]{1,2})[_\-](.+)$", stem)
    if m:
        info["date_code"] = m.group(1)
        season_key = m.group(2).lower()
        info["season"] = SEASON_MAP.get(season_key, m.group(2))
        if not info["sample_code"]:
            info["sample_code"] = m.group(3)
    return info


def _find_existing_mzml(raw_path: Path, mzml_dir: Path, sample_id: str) -> Optional[Path]:
    candidates = [
        mzml_dir / f"{sample_id}.mzML",
        mzml_dir / f"{sample_id}.mzml",
        raw_path.with_suffix(".mzML"),
        raw_path.with_suffix(".mzml"),
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def discover_inputs(
    search_dirs: Sequence[Path],
    mzml_dir: Path,
    recursive: bool,
    is_blank: bool = False,
    sample_filter: Optional[str] = None,
) -> List[SampleRecord]:
    records_by_key: Dict[str, SampleRecord] = {}
    standalone_mzmls: List[Tuple[Path, Path]] = []

    for base_dir in search_dirs:
        if not base_dir.exists():
            continue

        # Allow passing a single .raw file, .raw/ directory, or .mzML file directly
        if base_dir.is_file():
            lower = base_dir.name.lower()
            if lower.endswith(".raw"):
                sample_id = base_dir.stem
                meta = parse_taxonomy_and_filename(base_dir, base_dir.parent)
                mzml = _find_existing_mzml(base_dir, mzml_dir, sample_id)
                records_by_key[str(base_dir.resolve())] = SampleRecord(
                    sample_id=sample_id,
                    raw_path=base_dir,
                    mzml_path=mzml,
                    vendor=detect_raw_vendor(base_dir),
                    is_blank=is_blank,
                    **meta,
                )
            elif lower.endswith(".mzml"):
                standalone_mzmls.append((base_dir, base_dir.parent))
            continue

        if base_dir.is_dir() and base_dir.name.lower().endswith(".raw"):
            sample_id = base_dir.stem
            meta = parse_taxonomy_and_filename(base_dir, base_dir.parent)
            mzml = _find_existing_mzml(base_dir, mzml_dir, sample_id)
            records_by_key[str(base_dir.resolve())] = SampleRecord(
                sample_id=sample_id,
                raw_path=base_dir,
                mzml_path=mzml,
                vendor="waters_dir",
                is_blank=is_blank,
                **meta,
            )
            continue

        if recursive:
            for dirpath, dirnames, filenames in os.walk(base_dir):
                cur = Path(dirpath)
                waters_dirs = [d for d in dirnames if d.lower().endswith(".raw")]
                for wd in waters_dirs:
                    dirnames.remove(wd)
                    raw_path = cur / wd
                    sample_id = raw_path.stem
                    meta = parse_taxonomy_and_filename(raw_path, base_dir)
                    mzml = _find_existing_mzml(raw_path, mzml_dir, sample_id)
                    records_by_key[str(raw_path.resolve())] = SampleRecord(
                        sample_id=sample_id,
                        raw_path=raw_path,
                        mzml_path=mzml,
                        vendor="waters_dir",
                        is_blank=is_blank,
                        **meta,
                    )

                for fn in sorted(filenames):
                    if fn.startswith("."):
                        continue
                    fpath = cur / fn
                    lower = fn.lower()
                    if lower.endswith(".raw"):
                        sample_id = fpath.stem
                        meta = parse_taxonomy_and_filename(fpath, base_dir)
                        mzml = _find_existing_mzml(fpath, mzml_dir, sample_id)
                        records_by_key[str(fpath.resolve())] = SampleRecord(
                            sample_id=sample_id,
                            raw_path=fpath,
                            mzml_path=mzml,
                            vendor=detect_raw_vendor(fpath),
                            is_blank=is_blank,
                            **meta,
                        )
                    elif lower.endswith(".mzml"):
                        standalone_mzmls.append((fpath, base_dir))
        else:
            for entry in sorted(base_dir.iterdir()):
                if entry.name.startswith("."):
                    continue
                lower = entry.name.lower()
                if lower.endswith(".raw"):
                    sample_id = entry.stem
                    meta = parse_taxonomy_and_filename(entry, base_dir)
                    mzml = _find_existing_mzml(entry, mzml_dir, sample_id)
                    records_by_key[str(entry.resolve())] = SampleRecord(
                        sample_id=sample_id,
                        raw_path=entry,
                        mzml_path=mzml,
                        vendor=detect_raw_vendor(entry),
                        is_blank=is_blank,
                        **meta,
                    )
                elif entry.is_file() and lower.endswith(".mzml"):
                    standalone_mzmls.append((entry, base_dir))

    known_mzmls = {
        str(r.mzml_path.resolve()) for r in records_by_key.values() if r.mzml_path is not None
    }
    for mzml_path, base_dir in standalone_mzmls:
        resolved = str(mzml_path.resolve())
        if resolved in known_mzmls:
            continue
        meta = parse_taxonomy_and_filename(mzml_path, base_dir)
        records_by_key[resolved] = SampleRecord(
            sample_id=mzml_path.stem,
            raw_path=None,
            mzml_path=mzml_path,
            vendor="mzml_only",
            is_blank=is_blank,
            **meta,
        )

    # Deduplicate by sample_id (preferring an entry that already has an existing .mzML)
    dedup_by_id: Dict[str, SampleRecord] = {}
    for rec in records_by_key.values():
        prev = dedup_by_id.get(rec.sample_id)
        if prev is None or (prev.mzml_path is None and rec.mzml_path is not None):
            dedup_by_id[rec.sample_id] = rec

    records = sorted(dedup_by_id.values(), key=lambda r: (r.family, r.species, r.sample_id))

    if sample_filter:
        needle = sample_filter.lower().strip()
        if needle:
            records = [
                r
                for r in records
                if needle in r.sample_id.lower()
                or needle in r.species.lower()
                or needle in r.family.lower()
                or needle in r.sample_code.lower()
                or (r.raw_path and needle in str(r.raw_path).lower())
                or (r.mzml_path and needle in str(r.mzml_path).lower())
            ]

    return records


def write_manifest(records: Sequence[SampleRecord], out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "sample_id",
        "is_blank",
        "vendor",
        "family",
        "genus",
        "species",
        "sample_code",
        "date_code",
        "season",
        "raw_path",
        "mzml_path",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in records:
            writer.writerow(
                {
                    "sample_id": r.sample_id,
                    "is_blank": r.is_blank,
                    "vendor": r.vendor,
                    "family": r.family,
                    "genus": r.genus,
                    "species": r.species,
                    "sample_code": r.sample_code,
                    "date_code": r.date_code,
                    "season": r.season,
                    "raw_path": str(r.raw_path) if r.raw_path else "",
                    "mzml_path": str(r.mzml_path) if r.mzml_path else "",
                }
            )


# ---------------------------------------------------------------------------
# Stage 2: Raw -> mzML Conversion (Waters & Thermo)
# ---------------------------------------------------------------------------

def convert_to_mzml(
    record: SampleRecord,
    mzml_dir: Path,
    conv_cfg: Dict[str, Any],
    docker_ok: Optional[bool] = None,
    emit: Optional[Callable[[str], None]] = None,
) -> Optional[Path]:
    reuse = bool(conv_cfg.get("reuse_existing_mzml", True))
    if reuse and record.mzml_path and record.mzml_path.is_file():
        return record.mzml_path

    if record.raw_path is None:
        return record.mzml_path

    mzml_dir.mkdir(parents=True, exist_ok=True)
    expected_out = mzml_dir / f"{record.sample_id}.mzML"
    if reuse and expected_out.is_file():
        record.mzml_path = expected_out
        return expected_out

    backend = str(conv_cfg.get("backend", "auto")).lower()
    peak_picking = bool(conv_cfg.get("peak_picking", True))
    trfp_bin = _which(
        str(conv_cfg.get("thermorawfileparser_bin", "")),
        ["ThermoRawFileParser", "ThermoRawFileParser.sh", "thermorawfileparser"],
    )
    msconvert_bin = _which(
        str(conv_cfg.get("msconvert_bin", "")),
        ["msconvert", "msconvert.exe"],
    )

    if docker_ok is None:
        docker_ok = _docker_available()

    cmd: Optional[List[str]] = None
    raw_abs = record.raw_path.resolve()
    out_abs = mzml_dir.resolve()

    if record.vendor == "thermo_file":
        if backend in ("auto", "thermorawfileparser") and trfp_bin:
            cmd = [trfp_bin, f"-i={raw_abs}", f"-o={out_abs}", "-f=2"]
            if not peak_picking:
                cmd.append("-p")
        elif backend in ("auto", "msconvert") and msconvert_bin:
            cmd = [msconvert_bin, str(raw_abs), "--mzML", "--64", "--zlib", "-o", str(out_abs)]
            if peak_picking:
                cmd.extend(["--filter", "peakPicking vendor msLevel=1-"])
        elif backend in ("auto", "docker_thermo") and docker_ok:
            image = str(
                conv_cfg.get(
                    "docker_thermo_image",
                    "quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1",
                )
            )
            cmd = [
                "docker",
                "run",
                "--rm",
                "--platform",
                "linux/amd64",
            ]
            # Avoid Mono amd64 JIT 32-bit offset SIGABRT crash under Apple Silicon emulation
            if platform.machine().lower() in ("arm64", "aarch64"):
                cmd.extend(["-e", "MONO_ENV_OPTIONS=--interpreter"])
            cmd.extend([
                "-v",
                f"{raw_abs.parent}:/in:ro",
                "-v",
                f"{out_abs}:/out",
                image,
                "ThermoRawFileParser.sh",
                f"-i=/in/{raw_abs.name}",
                "-o=/out",
                "-f=2",
            ])
            if not peak_picking:
                cmd.append("-p")
        elif backend == "docker_pwiz" and docker_ok:
            image = str(
                conv_cfg.get(
                    "docker_pwiz_image",
                    "chambm/pwiz-skyline-i-agree-to-the-vendor-licenses:latest",
                )
            )
            cmd = [
                "docker",
                "run",
                "--rm",
                "--platform",
                "linux/amd64",
                "-v",
                f"{raw_abs.parent}:/in:ro",
                "-v",
                f"{out_abs}:/out",
                image,
                "wine",
                "msconvert",
                f"/in/{raw_abs.name}",
                "--mzML",
                "--64",
                "--zlib",
                "-o",
                "/out",
            ]
            if peak_picking:
                cmd.extend(["--filter", "peakPicking vendor msLevel=1-"])
    else:
        if backend in ("auto", "msconvert") and msconvert_bin:
            cmd = [msconvert_bin, str(raw_abs), "--mzML", "--64", "--zlib", "-o", str(out_abs)]
            if peak_picking:
                cmd.extend(["--filter", "peakPicking vendor msLevel=1-"])
        elif backend in ("auto", "docker_pwiz") and docker_ok:
            image = str(
                conv_cfg.get(
                    "docker_pwiz_image",
                    "chambm/pwiz-skyline-i-agree-to-the-vendor-licenses:latest",
                )
            )
            cmd = [
                "docker",
                "run",
                "--rm",
                "--platform",
                "linux/amd64",
                "-v",
                f"{raw_abs.parent}:/in:ro",
                "-v",
                f"{out_abs}:/out",
                image,
                "wine",
                "msconvert",
                f"/in/{raw_abs.name}",
                "--mzML",
                "--64",
                "--zlib",
                "-o",
                "/out",
            ]
            if peak_picking:
                cmd.extend(["--filter", "peakPicking vendor msLevel=1-"])

    if cmd is None:
        msg = (
            f"No converter available for {record.sample_id} ({record.vendor}). "
            "Start Docker Desktop or install ThermoRawFileParser / ProteoWizard msconvert."
        )
        LOG.warning(msg)
        if emit:
            emit(f"[WARN] {msg}")
        return None

    msg = f"Converting {record.sample_id} ({record.vendor}) -> {expected_out.name}"
    LOG.info(msg)
    if emit:
        emit(msg)
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as exc:
        err = f"Conversion failed for {record.sample_id}: {exc}"
        LOG.error(err)
        if emit:
            emit(f"[ERROR] {err}")
        return None

    if expected_out.is_file():
        record.mzml_path = expected_out
        return expected_out

    alt = mzml_dir / f"{record.sample_id}.mzml"
    if alt.is_file():
        record.mzml_path = alt
        return alt
    return None


# ---------------------------------------------------------------------------
# Stage 3: Streaming mzML MS2 Parser + Waters LockMass Stripping
# ---------------------------------------------------------------------------

def _decode_binary_array(b64_text: str, is_64bit: bool, is_zlib: bool) -> List[float]:
    if not b64_text:
        return []
    raw = base64.b64decode(b64_text.strip())
    if is_zlib:
        raw = zlib.decompress(raw)
    fmt_char = "d" if is_64bit else "f"
    elem_size = 8 if is_64bit else 4
    count = len(raw) // elem_size
    if count == 0:
        return []
    return list(struct.unpack(f"<{count}{fmt_char}", raw[: count * elem_size]))


def _is_waters_lockmass(
    polarity: str,
    precursor_mz: Optional[float],
    native_id: str,
    filter_string: str,
    lm_cfg: Dict[str, Any],
) -> bool:
    if not lm_cfg.get("enabled", True):
        return False

    if lm_cfg.get("strip_lockmass_function", True):
        combined = f"{native_id} {filter_string}".lower()
        if "lockmass" in combined or "lock mass" in combined:
            return True

    if precursor_mz is not None:
        tol = float(lm_cfg.get("mz_tolerance_da", 0.02))
        pos_mz = float(lm_cfg.get("positive_mz", 556.2771))
        neg_mz = float(lm_cfg.get("negative_mz", 554.2615))
        if polarity == "positive" and abs(precursor_mz - pos_mz) <= tol:
            return True
        if polarity == "negative" and abs(precursor_mz - neg_mz) <= tol:
            return True
        if polarity == "unknown" and (
            abs(precursor_mz - pos_mz) <= tol or abs(precursor_mz - neg_mz) <= tol
        ):
            return True

    return False


def parse_mzml_ms2(
    record: SampleRecord,
    cfg: Dict[str, Any],
    emit: Optional[Callable[[str], None]] = None,
) -> Tuple[List[MS2Spectrum], Dict[str, int]]:
    assert record.mzml_path is not None
    acq_cfg = cfg.get("acquisition", {})
    lm_cfg = cfg.get("waters_lockmass", {})
    prep_cfg = cfg.get("preprocessing", {})

    pol_filter = str(acq_cfg.get("polarity", "both")).lower()
    min_rt = prep_cfg.get("min_rt_sec")
    max_rt = prep_cfg.get("max_rt_sec")
    min_mz = float(prep_cfg.get("min_fragment_mz", 50.0))
    max_mz = float(prep_cfg.get("max_fragment_mz", 1500.0))
    min_rel_int = float(prep_cfg.get("min_relative_intensity", 0.01))
    min_peaks = int(prep_cfg.get("min_peaks", 3))
    min_prec_int = float(prep_cfg.get("min_precursor_intensity", 0.0))
    rm_prec = bool(prep_cfg.get("remove_precursor_peak", False))
    rm_prec_tol = float(prep_cfg.get("remove_precursor_tolerance_da", 0.05))

    stats = {
        "ms1_scans": 0,
        "ms2_total": 0,
        "ms2_no_precursor": 0,
        "lockmass_stripped": 0,
        "polarity_filtered": 0,
        "rt_filtered": 0,
        "low_quality_filtered": 0,
        "ms2_kept": 0,
    }
    spectra: List[MS2Spectrum] = []

    for _event, elem in ET.iterparse(str(record.mzml_path), events=("end",)):
        if not elem.tag.endswith("spectrum"):
            continue

        ms_level = None
        polarity = "unknown"
        rt_sec = 0.0
        precursor_mz: Optional[float] = None
        isolation_mz: Optional[float] = None
        precursor_int = 0.0
        base_peak_int = 0.0
        tic = 0.0
        charge = 1
        ce: Optional[float] = None
        filter_string = ""
        native_id = elem.attrib.get("id", "")

        mzs: List[float] = []
        intensities: List[float] = []

        for child in elem:
            ctag = child.tag.rsplit("}", 1)[-1]
            if ctag == "cvParam":
                acc = child.attrib.get("accession")
                val = child.attrib.get("value", "")
                if acc == MS_MS_LEVEL:
                    ms_level = val
                elif acc == MS_POS_SCAN:
                    polarity = "positive"
                elif acc == MS_NEG_SCAN:
                    polarity = "negative"
                elif acc == MS_BASE_PEAK_INT and val:
                    base_peak_int = float(val)
                elif acc == MS_TIC and val:
                    tic = float(val)
            elif ctag == "scanList":
                for sub in child.iter():
                    if sub.tag.endswith("cvParam"):
                        acc = sub.attrib.get("accession")
                        val = sub.attrib.get("value", "")
                        if acc == MS_SCAN_START_TIME and val:
                            rt_val = float(val)
                            if (
                                sub.attrib.get("unitAccession") == UO_MINUTE
                                or "min" in sub.attrib.get("unitName", "").lower()
                            ):
                                rt_sec = rt_val * 60.0
                            else:
                                rt_sec = rt_val
                        elif acc == MS_FILTER_STRING:
                            filter_string = val
            elif ctag == "precursorList":
                for sub in child.iter():
                    if sub.tag.endswith("cvParam"):
                        acc = sub.attrib.get("accession")
                        val = sub.attrib.get("value", "")
                        if acc == MS_SELECTED_ION_MZ and val and precursor_mz is None:
                            precursor_mz = float(val)
                        elif acc == MS_ISOLATION_TARGET_MZ and val and isolation_mz is None:
                            isolation_mz = float(val)
                        elif acc == MS_PEAK_INTENSITY and val and precursor_int == 0.0:
                            precursor_int = float(val)
                        elif acc == MS_CHARGE_STATE and val:
                            try:
                                charge = int(float(val))
                            except ValueError:
                                charge = 1
                        elif acc == MS_COLLISION_ENERGY and val:
                            try:
                                ce = float(val)
                            except ValueError:
                                ce = None
            elif ctag == "binaryDataArrayList":
                if ms_level == "2":
                    for bda in child:
                        if not bda.tag.endswith("binaryDataArray"):
                            continue
                        is_64 = False
                        is_zlib = False
                        kind = None
                        b64_text = ""
                        for bsub in bda:
                            btag = bsub.tag.rsplit("}", 1)[-1]
                            if btag == "cvParam":
                                acc = bsub.attrib.get("accession")
                                if acc == MS_FLOAT_64:
                                    is_64 = True
                                elif acc == MS_FLOAT_32:
                                    is_64 = False
                                elif acc == MS_ZLIB:
                                    is_zlib = True
                                elif acc == MS_MZ_ARRAY:
                                    kind = "mz"
                                elif acc == MS_INTENSITY_ARRAY:
                                    kind = "int"
                            elif btag == "binary" and bsub.text:
                                b64_text = bsub.text
                        if kind == "mz":
                            mzs = _decode_binary_array(b64_text, is_64, is_zlib)
                        elif kind == "int":
                            intensities = _decode_binary_array(b64_text, is_64, is_zlib)

        elem.clear()

        if ms_level == "1":
            stats["ms1_scans"] += 1
            continue
        if ms_level != "2":
            continue

        stats["ms2_total"] += 1
        prec_mz = precursor_mz if precursor_mz is not None else isolation_mz
        if prec_mz is None:
            stats["ms2_no_precursor"] += 1
            continue

        if _is_waters_lockmass(polarity, prec_mz, native_id, filter_string, lm_cfg):
            stats["lockmass_stripped"] += 1
            continue

        if pol_filter in ("positive", "negative") and polarity != pol_filter:
            stats["polarity_filtered"] += 1
            continue

        if min_rt is not None and rt_sec < float(min_rt):
            stats["rt_filtered"] += 1
            continue
        if max_rt is not None and rt_sec > float(max_rt):
            stats["rt_filtered"] += 1
            continue

        if precursor_int == 0.0:
            precursor_int = base_peak_int if base_peak_int > 0 else tic
        if precursor_int < min_prec_int:
            stats["low_quality_filtered"] += 1
            continue

        if not mzs or len(mzs) != len(intensities):
            stats["low_quality_filtered"] += 1
            continue

        paired = [
            (m, i)
            for m, i in zip(mzs, intensities)
            if i > 0.0
            and min_mz <= m <= max_mz
            and not (rm_prec and abs(m - prec_mz) <= rm_prec_tol)
        ]
        if not paired:
            stats["low_quality_filtered"] += 1
            continue

        max_int = max(i for _, i in paired)
        if max_int <= 0.0:
            stats["low_quality_filtered"] += 1
            continue

        cleaned = [(m, i / max_int) for m, i in paired if (i / max_int) >= min_rel_int]
        if len(cleaned) < min_peaks:
            stats["low_quality_filtered"] += 1
            continue

        cleaned.sort(key=lambda x: x[0])
        scan_match = re.search(r"scan=(\d+)", native_id)
        scan_num = scan_match.group(1) if scan_match else str(stats["ms2_total"])
        pol_tag = "P" if polarity == "positive" else ("N" if polarity == "negative" else "U")
        feature_id = f"{record.sample_id}_s{scan_num}_{pol_tag}"

        spectra.append(
            MS2Spectrum(
                feature_id=feature_id,
                sample_id=record.sample_id,
                scan_id=native_id or f"scan={scan_num}",
                polarity=polarity,
                precursor_mz=prec_mz,
                rt_sec=rt_sec,
                precursor_intensity=precursor_int,
                tic=tic,
                charge=charge,
                collision_energy=ce,
                filter_string=filter_string,
                mzs=[m for m, _ in cleaned],
                intensities=[i for _, i in cleaned],
                family=record.family,
                genus=record.genus,
                species=record.species,
                sample_code=record.sample_code,
                season=record.season,
            )
        )
        stats["ms2_kept"] += 1

    if stats["ms2_total"] > 0 and stats["ms2_no_precursor"] == stats["ms2_total"]:
        warn = (
            f"{record.sample_id}: All {stats['ms2_total']} MS2 scans lack a precursor m/z — "
            "this looks like Waters MS^E / HDMS^E (all-ion fragmentation), which requires "
            "chromatographic deconvolution before spectral matching."
        )
        LOG.warning(warn)
        if emit:
            emit(f"[WARN] {warn}")

    return spectra, stats


def deduplicate_ms2(spectra: List[MS2Spectrum], prep_cfg: Dict[str, Any]) -> List[MS2Spectrum]:
    if not prep_cfg.get("deduplicate_features", True) or not spectra:
        return spectra

    mz_tol = float(prep_cfg.get("dedup_mz_tolerance_da", 0.01))
    rt_tol = float(prep_cfg.get("dedup_rt_tolerance_sec", 20.0))

    ordered = sorted(spectra, key=lambda s: (s.precursor_intensity, s.tic), reverse=True)
    kept: List[MS2Spectrum] = []
    for spec in ordered:
        merged = False
        for rep in kept:
            if (
                rep.polarity == spec.polarity
                and abs(rep.precursor_mz - spec.precursor_mz) <= mz_tol
                and abs(rep.rt_sec - spec.rt_sec) <= rt_tol
            ):
                rep.merged_scans += 1
                merged = True
                break
        if not merged:
            kept.append(spec)

    kept.sort(key=lambda s: (s.rt_sec, s.precursor_mz))
    return kept


# ---------------------------------------------------------------------------
# Stage 4: Blank Subtraction
# ---------------------------------------------------------------------------

def apply_blank_subtraction(
    sample_spectra: List[MS2Spectrum],
    blank_spectra: List[MS2Spectrum],
    blank_cfg: Dict[str, Any],
) -> Tuple[List[MS2Spectrum], int]:
    if not blank_cfg.get("enabled", True) or not blank_spectra:
        return sample_spectra, 0

    mz_tol = float(blank_cfg.get("mz_tolerance_da", 0.015))
    rt_tol = float(blank_cfg.get("rt_tolerance_sec", 30.0))
    fold = float(blank_cfg.get("sample_to_blank_fold_change", 5.0))

    blanks_by_pol: Dict[str, List[Tuple[float, float, float]]] = {}
    for b in blank_spectra:
        blanks_by_pol.setdefault(b.polarity, []).append(
            (b.precursor_mz, b.rt_sec, b.precursor_intensity)
        )

    kept: List[MS2Spectrum] = []
    removed = 0
    for spec in sample_spectra:
        b_list = blanks_by_pol.get(spec.polarity, [])
        max_blank_int = 0.0
        matched_blank = False
        for b_mz, b_rt, b_int in b_list:
            if abs(spec.precursor_mz - b_mz) <= mz_tol and abs(spec.rt_sec - b_rt) <= rt_tol:
                matched_blank = True
                if b_int > max_blank_int:
                    max_blank_int = b_int
        if matched_blank and (max_blank_int <= 0 or spec.precursor_intensity < fold * max_blank_int):
            spec.is_blank_flagged = True
            removed += 1
        else:
            kept.append(spec)
    return kept, removed


# ---------------------------------------------------------------------------
# Stage 5: Reference Library Loader (.mgf & .msp) + Spectral Matching
# ---------------------------------------------------------------------------

def _normalize_polarity(raw_pol: str, charge: str = "", adduct: str = "") -> str:
    txt = f"{raw_pol} {charge} {adduct}".lower()
    if "neg" in txt or "1-" in txt or "]-" in txt or "[m-h]" in txt or "-h]-" in txt:
        return "negative"
    if "pos" in txt or "1+" in txt or "]+" in txt or "[m+h]" in txt or "+h]+" in txt:
        return "positive"
    return "unknown"


def load_reference_mgf(mgf_path: Path, prep_cfg: Dict[str, Any]) -> List[LibrarySpectrum]:
    if not mgf_path.is_file():
        return []

    min_rel_int = float(prep_cfg.get("min_relative_intensity", 0.01))
    min_peaks = int(prep_cfg.get("min_peaks", 3))
    library: List[LibrarySpectrum] = []

    in_ions = False
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    idx = 0

    with mgf_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            upper = line.upper()
            if upper == "BEGIN IONS":
                in_ions = True
                meta = {}
                peaks = []
                continue
            if upper == "END IONS":
                in_ions = False
                idx += 1
                pepmass_str = meta.get("PEPMASS", "").split()[0] if meta.get("PEPMASS") else ""
                try:
                    prec_mz = float(pepmass_str)
                except ValueError:
                    continue
                if not peaks:
                    continue
                max_i = max(i for _, i in peaks)
                if max_i <= 0:
                    continue
                cleaned = [(m, i / max_i) for m, i in peaks if (i / max_i) >= min_rel_int]
                if len(cleaned) < min_peaks:
                    continue
                cleaned.sort(key=lambda x: x[0])

                spec_id = (
                    meta.get("SPECTRUMID")
                    or meta.get("SCANS")
                    or meta.get("TITLE")
                    or f"{mgf_path.stem}_{idx}"
                )
                name = (
                    meta.get("NAME")
                    or meta.get("COMPOUND_NAME")
                    or meta.get("TITLE")
                    or spec_id
                )
                adduct = meta.get("ADDUCT") or meta.get("PRECURSOR_TYPE") or ""
                pol = _normalize_polarity(
                    meta.get("IONMODE", ""), meta.get("CHARGE", ""), adduct
                )
                library.append(
                    LibrarySpectrum(
                        spectrum_id=spec_id,
                        name=name,
                        polarity=pol,
                        precursor_mz=prec_mz,
                        adduct=adduct,
                        formula=meta.get("FORMULA") or meta.get("MOLECULAR_FORMULA") or "",
                        inchikey=meta.get("INCHIKEY") or meta.get("INCHIAUX") or "",
                        smiles=meta.get("SMILES") or "",
                        mzs=[m for m, _ in cleaned],
                        intensities=[i for _, i in cleaned],
                        source_file=mgf_path.name,
                        raw_metadata=dict(meta),
                    )
                )
                continue

            if not in_ions:
                continue

            if "=" in line:
                k, v = line.split("=", 1)
                meta[k.strip().upper()] = v.strip()
            else:
                parts = line.split()
                if len(parts) >= 2:
                    try:
                        peaks.append((float(parts[0]), float(parts[1])))
                    except ValueError:
                        pass

    return library


def load_reference_msp(msp_path: Path, prep_cfg: Dict[str, Any]) -> List[LibrarySpectrum]:
    if not msp_path.is_file():
        return []

    min_rel_int = float(prep_cfg.get("min_relative_intensity", 0.01))
    min_peaks = int(prep_cfg.get("min_peaks", 3))
    library: List[LibrarySpectrum] = []

    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    in_peaks = False
    idx = 0

    def _flush() -> None:
        nonlocal idx, meta, peaks, in_peaks
        if not meta and not peaks:
            return
        idx += 1
        prec_str = (
            meta.get("PRECURSORMZ")
            or meta.get("PRECURSOR_MZ")
            or meta.get("EXACTMASS")
            or meta.get("MW")
            or ""
        )
        prec_token = prec_str.split()[0] if prec_str else ""
        try:
            prec_mz = float(prec_token)
        except ValueError:
            meta = {}
            peaks = []
            in_peaks = False
            return

        if peaks:
            max_i = max(i for _, i in peaks)
            if max_i > 0:
                cleaned = [(m, i / max_i) for m, i in peaks if (i / max_i) >= min_rel_int]
                if len(cleaned) >= min_peaks:
                    cleaned.sort(key=lambda x: x[0])
                    spec_id = (
                        meta.get("DB#")
                        or meta.get("SPECTRUMID")
                        or meta.get("ACCESSION")
                        or f"{msp_path.stem}_{idx}"
                    )
                    name = meta.get("NAME") or meta.get("COMPOUND_NAME") or spec_id
                    adduct = (
                        meta.get("PRECURSOR_TYPE")
                        or meta.get("PRECURSORTYPE")
                        or meta.get("ADDUCT")
                        or ""
                    )
                    pol = _normalize_polarity(
                        meta.get("ION_MODE", "") or meta.get("IONMODE", ""),
                        meta.get("CHARGE", ""),
                        adduct,
                    )
                    library.append(
                        LibrarySpectrum(
                            spectrum_id=spec_id,
                            name=name,
                            polarity=pol,
                            precursor_mz=prec_mz,
                            adduct=adduct,
                            formula=meta.get("FORMULA") or "",
                            inchikey=meta.get("INCHIKEY") or "",
                            smiles=meta.get("SMILES") or meta.get("ISOMERIC_SMILES") or "",
                            mzs=[m for m, _ in cleaned],
                            intensities=[i for _, i in cleaned],
                            source_file=msp_path.name,
                            raw_metadata=dict(meta),
                        )
                    )
        meta = {}
        peaks = []
        in_peaks = False

    with msp_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                if meta or peaks:
                    _flush()
                continue

            if not in_peaks:
                if ":" in line:
                    k, v = line.split(":", 1)
                    key = k.strip().upper().replace(" ", "_")
                    val = v.strip()
                    if key == "NAME" and (meta or peaks):
                        _flush()
                    meta[key] = val
                    if key in ("NUM_PEAKS", "NUMPEAKS"):
                        in_peaks = True
                    continue

            for chunk in line.split(";"):
                chunk = chunk.strip()
                if not chunk:
                    continue
                parts = chunk.split()
                if len(parts) >= 2:
                    try:
                        peaks.append((float(parts[0]), float(parts[1])))
                    except ValueError:
                        if ":" in line:
                            _flush()
                            k, v = line.split(":", 1)
                            meta[k.strip().upper().replace(" ", "_")] = v.strip()
                        break

    _flush()
    return library


def load_reference_libraries(
    ref_lib_path: Path,
    prep_cfg: Dict[str, Any],
    emit: Optional[Callable[[str], None]] = None,
) -> Tuple[List[LibrarySpectrum], List[Path]]:
    files: List[Path] = []
    if ref_lib_path.is_file():
        files = [ref_lib_path]
    else:
        lib_dir = ref_lib_path if ref_lib_path.is_dir() else ref_lib_path.parent
        if lib_dir.is_dir():
            files = sorted(
                p
                for p in lib_dir.iterdir()
                if p.is_file() and p.suffix.lower() in (".mgf", ".msp")
            )

    spectra: List[LibrarySpectrum] = []
    for fpath in files:
        ext = fpath.suffix.lower()
        if ext == ".mgf":
            loaded = load_reference_mgf(fpath, prep_cfg)
        elif ext == ".msp":
            loaded = load_reference_msp(fpath, prep_cfg)
        else:
            continue
        msg = f"Loaded {len(loaded):,} reference spectra from {fpath.name}"
        LOG.info(msg)
        if emit:
            emit(msg)
        spectra.extend(loaded)
    return spectra, files


def _pure_python_cosine(
    q_mzs: Sequence[float],
    q_ints: Sequence[float],
    r_mzs: Sequence[float],
    r_ints: Sequence[float],
    tolerance: float,
    precursor_shift: Optional[float] = None,
) -> Tuple[float, int]:
    q_w = [math.sqrt(max(0.0, i)) for i in q_ints]
    r_w = [math.sqrt(max(0.0, i)) for i in r_ints]
    q_norm = math.sqrt(sum(w * w for w in q_w))
    r_norm = math.sqrt(sum(w * w for w in r_w))
    if q_norm == 0.0 or r_norm == 0.0:
        return 0.0, 0

    candidates: List[Tuple[float, int, int]] = []
    for qi, (qm, qw) in enumerate(zip(q_mzs, q_w)):
        for ri, (rm, rw) in enumerate(zip(r_mzs, r_w)):
            diff = qm - rm
            if abs(diff) <= tolerance or (
                precursor_shift is not None and abs(diff - precursor_shift) <= tolerance
            ):
                candidates.append((qw * rw, qi, ri))

    if not candidates:
        return 0.0, 0

    candidates.sort(key=lambda x: x[0], reverse=True)
    used_q = set()
    used_r = set()
    dot = 0.0
    matched = 0
    for prod, qi, ri in candidates:
        if qi not in used_q and ri not in used_r:
            used_q.add(qi)
            used_r.add(ri)
            dot += prod
            matched += 1

    return min(1.0, dot / (q_norm * r_norm)), matched


def _extract_pair_score(res: Any) -> Tuple[float, int]:
    try:
        return float(res["score"]), int(res["matches"])
    except (TypeError, KeyError, IndexError):
        pass
    if hasattr(res, "item"):
        item = res.item()
        if isinstance(item, tuple) and len(item) >= 2:
            return float(item[0]), int(item[1])
    if isinstance(res, (tuple, list)) and len(res) >= 2:
        return float(res[0]), int(res[1])
    return 0.0, 0


def match_against_library(
    queries: List[MS2Spectrum],
    library: List[LibrarySpectrum],
    match_cfg: Dict[str, Any],
    emit: Optional[Callable[[str], None]] = None,
) -> Tuple[List[MatchHit], Dict[str, LibrarySpectrum]]:
    if not queries or not library:
        return [], {}

    metric_name = str(match_cfg.get("metric", "modified_cosine")).lower()
    frag_tol = float(match_cfg.get("fragment_mz_tolerance_da", 0.02))
    prec_ppm_tol = float(match_cfg.get("precursor_mz_tolerance_ppm", 15.0))
    min_score = float(match_cfg.get("min_cosine_score", 0.70))
    min_matched = int(match_cfg.get("min_matched_peaks", 4))
    same_pol = bool(match_cfg.get("require_same_polarity", True))
    top_n = int(match_cfg.get("top_n_hits", 3))

    lib_by_id = {s.spectrum_id: s for s in library}
    hits: List[MatchHit] = []

    use_matchms = bool(HAS_MATCHMS and np is not None)
    engine = "matchms" if use_matchms else "built-in"
    msg = (
        f"Scoring {len(queries):,} query spectra vs {len(library):,} library spectra "
        f"using {engine} ({metric_name})..."
    )
    LOG.info(msg)
    if emit:
        emit(msg)

    similarity = None
    if use_matchms:
        similarity = (
            ModifiedCosine(tolerance=frag_tol)
            if metric_name == "modified_cosine"
            else CosineGreedy(tolerance=frag_tol)
        )

    use_shift = metric_name == "modified_cosine"
    pol_groups = ["positive", "negative", "unknown"] if same_pol else ["all"]

    for pol in pol_groups:
        q_sub = queries if pol == "all" else [q for q in queries if q.polarity == pol]
        r_sub = (
            list(library)
            if pol == "all"
            else [r for r in library if r.polarity == pol or r.polarity == "unknown"]
        )
        if not q_sub or not r_sub:
            continue

        r_sub.sort(key=lambda r: r.precursor_mz)
        r_precursors = [r.precursor_mz for r in r_sub]
        r_ms_cache: Dict[int, Any] = {}

        for q in q_sub:
            da_window = q.precursor_mz * prec_ppm_tol * 1e-6
            lo = bisect.bisect_left(r_precursors, q.precursor_mz - da_window)
            hi = bisect.bisect_right(r_precursors, q.precursor_mz + da_window)
            if lo >= hi:
                continue

            q_ms = None
            if use_matchms:
                q_ms = MatchMSSpectrum(
                    mz=np.array(q.mzs, dtype=float),
                    intensities=np.array(q.intensities, dtype=float),
                    metadata={"precursor_mz": q.precursor_mz, "id": q.feature_id},
                )

            scored = []
            for ri in range(lo, hi):
                ref = r_sub[ri]
                if use_matchms and similarity is not None:
                    r_ms = r_ms_cache.get(ri)
                    if r_ms is None:
                        r_ms = MatchMSSpectrum(
                            mz=np.array(ref.mzs, dtype=float),
                            intensities=np.array(ref.intensities, dtype=float),
                            metadata={"precursor_mz": ref.precursor_mz, "id": ref.spectrum_id},
                        )
                        r_ms_cache[ri] = r_ms
                    sc_val, n_match = _extract_pair_score(similarity.pair(r_ms, q_ms))
                else:
                    shift = (q.precursor_mz - ref.precursor_mz) if use_shift else None
                    sc_val, n_match = _pure_python_cosine(
                        q.mzs, q.intensities, ref.mzs, ref.intensities, frag_tol, shift
                    )
                if sc_val >= min_score and n_match >= min_matched:
                    scored.append((sc_val, n_match, ref))

            scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
            for rank, (sc_val, n_match, ref) in enumerate(scored[:top_n], start=1):
                ppm_err = ((q.precursor_mz - ref.precursor_mz) / ref.precursor_mz) * 1e6
                hits.append(
                    MatchHit(
                        feature_id=q.feature_id,
                        sample_id=q.sample_id,
                        family=q.family,
                        genus=q.genus,
                        species=q.species,
                        sample_code=q.sample_code,
                        season=q.season,
                        polarity=q.polarity,
                        query_precursor_mz=q.precursor_mz,
                        rt_sec=q.rt_sec,
                        precursor_intensity=q.precursor_intensity,
                        library_id=ref.spectrum_id,
                        compound_name=ref.name,
                        adduct=ref.adduct,
                        formula=ref.formula,
                        inchikey=ref.inchikey,
                        smiles=ref.smiles,
                        library_precursor_mz=ref.precursor_mz,
                        precursor_ppm_error=ppm_err,
                        cosine_score=sc_val,
                        matched_peaks=n_match,
                        rank=rank,
                        library_source=ref.source_file,
                    )
                )

    hits.sort(key=lambda x: (-x.cosine_score, x.sample_id, x.feature_id, x.rank))
    return hits, lib_by_id


# ---------------------------------------------------------------------------
# Stage 6: Exports (CSVs, Unknowns .mgf, Mirror Plots)
# ---------------------------------------------------------------------------

def write_features_csv(
    features: Sequence[MS2Spectrum],
    top_hit_by_feature: Dict[str, MatchHit],
    out_csv: Path,
) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "feature_id",
        "sample_id",
        "family",
        "genus",
        "species",
        "sample_code",
        "season",
        "polarity",
        "precursor_mz",
        "rt_sec",
        "rt_min",
        "precursor_intensity",
        "tic",
        "charge",
        "collision_energy",
        "num_peaks",
        "merged_scans",
        "scan_id",
        "status",
        "top_hit_name",
        "top_hit_score",
        "top_hit_matched_peaks",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for f in features:
            hit = top_hit_by_feature.get(f.feature_id)
            writer.writerow(
                {
                    "feature_id": f.feature_id,
                    "sample_id": f.sample_id,
                    "family": f.family,
                    "genus": f.genus,
                    "species": f.species,
                    "sample_code": f.sample_code,
                    "season": f.season,
                    "polarity": f.polarity,
                    "precursor_mz": f"{f.precursor_mz:.5f}",
                    "rt_sec": f"{f.rt_sec:.2f}",
                    "rt_min": f"{f.rt_sec / 60.0:.3f}",
                    "precursor_intensity": f"{f.precursor_intensity:.1f}",
                    "tic": f"{f.tic:.1f}",
                    "charge": f.charge,
                    "collision_energy": ""
                    if f.collision_energy is None
                    else f"{f.collision_energy:.1f}",
                    "num_peaks": len(f.mzs),
                    "merged_scans": f.merged_scans,
                    "scan_id": f.scan_id,
                    "status": "identified" if hit else "unknown",
                    "top_hit_name": hit.compound_name if hit else "",
                    "top_hit_score": f"{hit.cosine_score:.4f}" if hit else "",
                    "top_hit_matched_peaks": hit.matched_peaks if hit else "",
                }
            )


def write_identifications_csv(hits: Sequence[MatchHit], out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "feature_id",
        "sample_id",
        "family",
        "genus",
        "species",
        "sample_code",
        "season",
        "polarity",
        "rank",
        "compound_name",
        "adduct",
        "formula",
        "inchikey",
        "smiles",
        "cosine_score",
        "matched_peaks",
        "query_precursor_mz",
        "library_precursor_mz",
        "precursor_ppm_error",
        "rt_sec",
        "precursor_intensity",
        "library_id",
        "library_source",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for h in hits:
            writer.writerow(
                {
                    "feature_id": h.feature_id,
                    "sample_id": h.sample_id,
                    "family": h.family,
                    "genus": h.genus,
                    "species": h.species,
                    "sample_code": h.sample_code,
                    "season": h.season,
                    "polarity": h.polarity,
                    "rank": h.rank,
                    "compound_name": h.compound_name,
                    "adduct": h.adduct,
                    "formula": h.formula,
                    "inchikey": h.inchikey,
                    "smiles": h.smiles,
                    "cosine_score": f"{h.cosine_score:.4f}",
                    "matched_peaks": h.matched_peaks,
                    "query_precursor_mz": f"{h.query_precursor_mz:.5f}",
                    "library_precursor_mz": f"{h.library_precursor_mz:.5f}",
                    "precursor_ppm_error": f"{h.precursor_ppm_error:.2f}",
                    "rt_sec": f"{h.rt_sec:.2f}",
                    "precursor_intensity": f"{h.precursor_intensity:.1f}",
                    "library_id": h.library_id,
                    "library_source": h.library_source,
                }
            )


def write_unknowns_mgf(unknowns: Sequence[MS2Spectrum], out_mgf: Path) -> None:
    out_mgf.parent.mkdir(parents=True, exist_ok=True)
    with out_mgf.open("w", encoding="utf-8") as fh:
        for idx, spec in enumerate(unknowns, start=1):
            charge_sign = (
                "+" if spec.polarity == "positive" else ("-" if spec.polarity == "negative" else "+")
            )
            fh.write("BEGIN IONS\n")
            fh.write(f"FEATURE_ID={spec.feature_id}\n")
            fh.write(f"SCANS={idx}\n")
            fh.write(
                f"TITLE={spec.feature_id} sample={spec.sample_id} species={spec.species or 'NA'}\n"
            )
            fh.write(f"PEPMASS={spec.precursor_mz:.6f} {spec.precursor_intensity:.1f}\n")
            fh.write(f"RTINSECONDS={spec.rt_sec:.3f}\n")
            fh.write(f"CHARGE={max(1, spec.charge)}{charge_sign}\n")
            fh.write(f"IONMODE={spec.polarity.capitalize()}\n")
            fh.write("MSLEVEL=2\n")
            if spec.family:
                fh.write(f"TAXONOMY_FAMILY={spec.family}\n")
            if spec.species:
                fh.write(f"TAXONOMY_SPECIES={spec.species}\n")
            for mz, inten in zip(spec.mzs, spec.intensities):
                fh.write(f"{mz:.5f} {inten:.6f}\n")
            fh.write("END IONS\n\n")


def _safe_filename(text: str, max_len: int = 60) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._\-]+", "_", text).strip("_")
    return cleaned[:max_len] or "match"


def render_mirror_plots(
    hits: Sequence[MatchHit],
    query_by_id: Dict[str, MS2Spectrum],
    lib_by_id: Dict[str, LibrarySpectrum],
    out_dir: Path,
    frag_tol: float,
    max_plots: int,
) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    top_hits = [h for h in hits if h.rank == 1]
    top_hits.sort(key=lambda h: h.cosine_score, reverse=True)
    selected = top_hits[:max_plots]
    rendered = 0

    for rank_idx, hit in enumerate(selected, start=1):
        q = query_by_id.get(hit.feature_id)
        r = lib_by_id.get(hit.library_id)
        if q is None or r is None:
            continue

        matched_q = set()
        matched_r = set()
        for qi, qm in enumerate(q.mzs):
            for ri, rm in enumerate(r.mzs):
                if abs(qm - rm) <= frag_tol:
                    matched_q.add(qi)
                    matched_r.add(ri)

        fname_base = (
            f"{rank_idx:03d}_{_safe_filename(hit.sample_id)}_{_safe_filename(hit.compound_name)}"
        )

        if plt is not None:
            fig, ax = plt.subplots(figsize=(9, 5), dpi=150)
            for qi, (mz, inten) in enumerate(zip(q.mzs, q.intensities)):
                color = "#1f77b4" if qi in matched_q else "#9ecae1"
                ax.vlines(mz, 0, inten, color=color, linewidth=1.3)
            for ri, (mz, inten) in enumerate(zip(r.mzs, r.intensities)):
                color = "#d62728" if ri in matched_r else "#f4a582"
                ax.vlines(mz, 0, -inten, color=color, linewidth=1.3)
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set_ylim(-1.12, 1.12)
            ax.set_xlabel("m/z")
            ax.set_ylabel("Relative Intensity (Query ↑ / Library ↓)")
            ax.set_title(
                f"{hit.compound_name} | Score={hit.cosine_score:.3f} ({hit.matched_peaks} peaks)\n"
                f"Query: {hit.feature_id} ({hit.polarity}, m/z {hit.query_precursor_mz:.4f}, "
                f"RT {hit.rt_sec/60:.2f} min, Δ={hit.precursor_ppm_error:+.1f} ppm)",
                fontsize=9.5,
            )
            fig.tight_layout()
            fig.savefig(out_dir / f"{fname_base}.png")
            plt.close(fig)
            rendered += 1
        else:
            all_mzs = list(q.mzs) + list(r.mzs)
            lo_mz = max(0.0, min(all_mzs) - 10.0)
            hi_mz = max(all_mzs) + 10.0
            span = max(1.0, hi_mz - lo_mz)
            W, H = 840, 440
            ml, mr, mt, mb = 65, 25, 60, 45
            pw, ph = W - ml - mr, H - mt - mb
            mid_y = mt + ph / 2.0

            def sx(mz_val: float) -> float:
                return ml + ((mz_val - lo_mz) / span) * pw

            lines = [
                f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" style="background:#fff;font-family:sans-serif">',
                f'<text x="{W/2}" y="22" text-anchor="middle" font-size="13" font-weight="bold">{html.escape(hit.compound_name)} | Cosine={hit.cosine_score:.3f} ({hit.matched_peaks} peaks)</text>',
                f'<text x="{W/2}" y="42" text-anchor="middle" font-size="11" fill="#444">Query: {html.escape(hit.feature_id)} ({hit.polarity}, m/z {hit.query_precursor_mz:.4f}, RT {hit.rt_sec/60:.2f} min, {hit.precursor_ppm_error:+.1f} ppm)</text>',
                f'<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="none" stroke="#ccc"/>',
                f'<line x1="{ml}" y1="{mid_y:.1f}" x2="{ml+pw}" y2="{mid_y:.1f}" stroke="#222" stroke-width="1"/>',
            ]
            for qi, (mz, inten) in enumerate(zip(q.mzs, q.intensities)):
                x = sx(mz)
                y = mid_y - inten * (ph * 0.45)
                col = "#1f77b4" if qi in matched_q else "#9ecae1"
                lines.append(
                    f'<line x1="{x:.1f}" y1="{mid_y:.1f}" x2="{x:.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="1.5"/>'
                )
            for ri, (mz, inten) in enumerate(zip(r.mzs, r.intensities)):
                x = sx(mz)
                y = mid_y + inten * (ph * 0.45)
                col = "#d62728" if ri in matched_r else "#f4a582"
                lines.append(
                    f'<line x1="{x:.1f}" y1="{mid_y:.1f}" x2="{x:.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="1.5"/>'
                )
            lines.append(
                f'<text x="{ml+pw/2}" y="{H-12}" text-anchor="middle" font-size="11">m/z ({lo_mz:.0f} – {hi_mz:.0f})</text>'
            )
            lines.append("</svg>")
            (out_dir / f"{fname_base}.svg").write_text("\n".join(lines), encoding="utf-8")
            rendered += 1

    return rendered


# ---------------------------------------------------------------------------
# Programmatic Pipeline Entrypoint (used by both Web App & CLI)
# ---------------------------------------------------------------------------

def execute_pipeline(
    cfg: Dict[str, Any],
    base_dir: Path,
    *,
    sample_filter: Optional[str] = None,
    limit: Optional[int] = None,
    skip_convert: bool = False,
    manifest_only: bool = False,
    emit: Optional[Callable[[str], None]] = None,
    progress_cb: Optional[Callable[[Dict[str, Any]], None]] = None,
) -> PipelineResult:
    cfg = _deep_merge(DEFAULT_CONFIG, cfg)
    paths_cfg = cfg["paths"]
    acq_cfg = cfg["acquisition"]
    conv_cfg = cfg["conversion"]
    prep_cfg = cfg["preprocessing"]
    blank_cfg = cfg["blank_subtraction"]
    match_cfg = cfg["matching"]

    def log(msg: str) -> None:
        LOG.info(msg)
        if emit:
            emit(msg)

    if str(acq_cfg.get("mode", "dda")).lower() != "dda":
        raise ValueError(
            f"acquisition.mode='{acq_cfg.get('mode')}' is not DDA. Waters MS^E / HDMS^E "
            "requires chromatographic deconvolution (e.g. MS-DIAL) prior to MS2 matching."
        )

    raw_dirs = [resolve_path(base_dir, str(d)) for d in paths_cfg.get("raw_dirs", ["data/raw"]) if str(d).strip()]
    blanks_dir = resolve_path(base_dir, str(paths_cfg.get("blanks_dir", "data/blanks")))
    mzml_dir = resolve_path(base_dir, str(paths_cfg.get("mzml_dir", "data/mzml")))
    ref_lib_path = resolve_path(base_dir, str(paths_cfg.get("reference_library", "libraries")))
    results_dir = resolve_path(base_dir, str(paths_cfg.get("results_dir", "results")))
    recursive = bool(paths_cfg.get("scan_recursive", True))

    mzml_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    samples = discover_inputs(
        search_dirs=raw_dirs,
        mzml_dir=mzml_dir,
        recursive=recursive,
        is_blank=False,
        sample_filter=sample_filter,
    )
    blanks = discover_inputs(
        search_dirs=[blanks_dir],
        mzml_dir=mzml_dir / "blanks",
        recursive=recursive,
        is_blank=True,
    )

    vendor_counts: Dict[str, int] = {}
    for s in samples:
        vendor_counts[s.vendor] = vendor_counts.get(s.vendor, 0) + 1

    log(f"Discovered {len(samples)} sample(s) {vendor_counts} and {len(blanks)} blank(s).")

    manifest_path = results_dir / "sample_manifest.csv"
    write_manifest(samples + blanks, manifest_path)

    if manifest_only:
        return PipelineResult(
            summary={
                "samples_discovered": len(samples),
                "blanks_discovered": len(blanks),
                "samples_processed": 0,
                "features_total": 0,
                "identified_features": 0,
                "total_hits": 0,
                "unknown_features": 0,
                "lockmass_stripped": 0,
                "blank_removed": 0,
                "mirror_plots": 0,
                "library_spectra": 0,
                "library_files": [],
                "vendor_counts": vendor_counts,
            },
            samples=samples,
            hits=[],
            features=[],
            query_by_id={},
            lib_by_id={},
            output_files={"manifest": str(manifest_path)},
        )

    all_samples = list(samples)
    if limit is not None and limit > 0:
        samples = samples[:limit]
        log(f"Limiting run to first {len(samples)} sample(s).")

    def _report_progress(stage: str, done: int, total: int, label: str = "") -> str:
        pct = round((done / total * 100.0), 1) if total > 0 else 100.0
        left = max(0, total - done)
        if progress_cb:
            progress_cb(
                {
                    "stage": stage,
                    "done": done,
                    "total": total,
                    "remaining": left,
                    "percent": pct,
                    "label": label,
                }
            )
        return f"[{stage} {done}/{total} | {pct:5.1f}% complete | {left} left]"

    if not skip_convert:
        docker_ok = _docker_available()
        for idx, b in enumerate(blanks, start=1):
            convert_to_mzml(b, mzml_dir / "blanks", conv_cfg, docker_ok=docker_ok, emit=emit)
            tag = _report_progress("Convert Blanks", idx, len(blanks), b.sample_id)
            log(f"{tag} Blank {b.sample_id}")

        total_conv = len(samples)
        for idx, s in enumerate(samples, start=1):
            had_mzml = bool(s.mzml_path and s.mzml_path.is_file())
            out_mzml = convert_to_mzml(s, mzml_dir, conv_cfg, docker_ok=docker_ok, emit=emit)
            status_txt = "reused existing .mzML" if had_mzml else ("converted OK" if out_mzml else "failed/skipped")
            tag = _report_progress("Convert", idx, total_conv, s.sample_id)
            log(f"{tag} {s.sample_id} ({status_txt})")
    else:
        log("Skipping .raw conversion; using existing .mzML files only.")

    write_manifest(all_samples + blanks, manifest_path)

    blank_spectra: List[MS2Spectrum] = []
    ready_blanks = [b for b in blanks if b.mzml_path and b.mzml_path.is_file()]
    for idx, b in enumerate(ready_blanks, start=1):
        b_specs, b_stats = parse_mzml_ms2(b, cfg, emit=emit)
        b_specs = deduplicate_ms2(b_specs, prep_cfg)
        blank_spectra.extend(b_specs)
        tag = _report_progress("Blanks", idx, len(ready_blanks), b.sample_id)
        log(
            f"{tag} Blank {b.sample_id}: {len(b_specs)} MS2 kept "
            f"({b_stats['lockmass_stripped']} LockMass stripped)"
        )

    all_features: List[MS2Spectrum] = []
    processed_count = 0
    total_lockmass = 0
    total_blank_removed = 0

    ready_samples = [s for s in samples if s.mzml_path and s.mzml_path.is_file()]
    total_ready = len(ready_samples)
    for idx, s in enumerate(ready_samples, start=1):
        processed_count += 1
        specs, stats = parse_mzml_ms2(s, cfg, emit=emit)
        total_lockmass += stats["lockmass_stripped"]
        specs = deduplicate_ms2(specs, prep_cfg)
        specs, n_blank_rm = apply_blank_subtraction(specs, blank_spectra, blank_cfg)
        total_blank_removed += n_blank_rm
        all_features.extend(specs)
        tag = _report_progress("Process", idx, total_ready, s.sample_id)
        log(
            f"{tag} Sample {s.sample_id} ({s.species or s.vendor}): "
            f"MS1={stats['ms1_scans']}, MS2={stats['ms2_total']}, "
            f"LockMass_stripped={stats['lockmass_stripped']}, "
            f"Blank_removed={n_blank_rm}, Features_kept={len(specs)}"
        )

    _report_progress("Library Match", 0, 1, "Matching MS2 spectra...")

    library, loaded_lib_files = load_reference_libraries(ref_lib_path, prep_cfg, emit=emit)
    if not library:
        log(
            f"[WARN] No .mgf or .msp library found in {ref_lib_path}. "
            "Exporting all features and unknowns.mgf without library IDs."
        )
        hits: List[MatchHit] = []
        lib_by_id: Dict[str, LibrarySpectrum] = {}
    else:
        log(
            f"Total reference spectra loaded: {len(library):,} from "
            f"{len(loaded_lib_files)} file(s)."
        )
        hits, lib_by_id = match_against_library(all_features, library, match_cfg, emit=emit)
        log(f"Found {len(hits):,} library match(es) across {len(all_features):,} features.")

    top_hit_by_feature: Dict[str, MatchHit] = {}
    for h in hits:
        if h.rank == 1:
            top_hit_by_feature[h.feature_id] = h

    unknowns = [f for f in all_features if f.feature_id not in top_hit_by_feature]
    query_by_id = {f.feature_id: f for f in all_features}

    features_csv = results_dir / "all_ms2_features.csv"
    ids_csv = results_dir / "identifications.csv"
    unknowns_mgf = results_dir / "unknowns.mgf"
    plots_dir = results_dir / "mirror_plots"

    write_features_csv(all_features, top_hit_by_feature, features_csv)
    write_identifications_csv(hits, ids_csv)
    write_unknowns_mgf(unknowns, unknowns_mgf)

    rendered = render_mirror_plots(
        hits=hits,
        query_by_id=query_by_id,
        lib_by_id=lib_by_id,
        out_dir=plots_dir,
        frag_tol=float(match_cfg.get("fragment_mz_tolerance_da", 0.02)),
        max_plots=int(match_cfg.get("max_mirror_plots", 50)),
    )

    report_html_path: Optional[Path] = None
    if all_features:
        try:
            from plant_ms.report import generate_report

            _report_progress("Report", 0, 1, "Generating HTML report & figures...")
            report_html_path = generate_report(results_dir)
            log(f"Generated interactive HTML report: {report_html_path}")
        except Exception as exc:
            log(f"[WARN] Skipped HTML report generation: {exc}")

    log(
        f"Done! Processed {processed_count} sample(s) -> {len(all_features):,} features "
        f"({len(top_hit_by_feature):,} identified, {len(unknowns):,} unknowns, "
        f"{total_lockmass} LockMass stripped, {total_blank_removed} blank-subtracted, "
        f"{rendered} mirror plot(s))."
    )

    output_files = {
        "manifest": str(manifest_path),
        "features": str(features_csv),
        "identifications": str(ids_csv),
        "unknowns": str(unknowns_mgf),
        "mirror_plots": str(plots_dir),
    }
    if report_html_path and report_html_path.is_file():
        output_files["report"] = str(report_html_path)

    return PipelineResult(
        summary={
            "samples_discovered": len(all_samples),
            "blanks_discovered": len(blanks),
            "samples_processed": processed_count,
            "features_total": len(all_features),
            "identified_features": len(top_hit_by_feature),
            "total_hits": len(hits),
            "unknown_features": len(unknowns),
            "lockmass_stripped": total_lockmass,
            "blank_removed": total_blank_removed,
            "mirror_plots": rendered,
            "library_spectra": len(library),
            "library_files": [p.name for p in loaded_lib_files],
            "vendor_counts": vendor_counts,
            "fragment_mz_tolerance_da": float(match_cfg.get("fragment_mz_tolerance_da", 0.02)),
        },
        samples=all_samples,
        hits=hits,
        features=all_features,
        query_by_id=query_by_id,
        lib_by_id=lib_by_id,
        output_files=output_files,
    )


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Plant LC-MS/MS metabolomics CLI pipeline (Thermo .raw, Waters .raw/, .mzML)."
    )
    p.add_argument(
        "--config",
        default=None,
        help="Path to config.yaml (defaults to ./config.yaml or ./config.example.yaml)",
    )
    p.add_argument("--input", default=None, help="Override input folder or file path")
    p.add_argument("--blanks", default=None, help="Override blanks folder path")
    p.add_argument("--libraries", default=None, help="Override reference library file or folder")
    p.add_argument("--results", default=None, help="Override results output folder")
    p.add_argument("--sample", default=None, help="Filter samples by substring")
    p.add_argument("--limit", type=int, default=None, help="Limit number of samples processed")
    p.add_argument("--polarity", choices=["both", "positive", "negative"], default=None)
    p.add_argument("--skip-convert", action="store_true", help="Process only existing .mzML files")
    p.add_argument("--manifest-only", action="store_true", help="Only generate sample_manifest.csv")
    p.add_argument("-v", "--verbose", action="store_true")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )

    repo_root = Path(__file__).resolve().parent.parent
    if args.config:
        cfg_path = Path(args.config).resolve()
    elif (repo_root / "config.yaml").is_file():
        cfg_path = repo_root / "config.yaml"
    else:
        cfg_path = repo_root / "config.example.yaml"

    base_dir = cfg_path.parent if cfg_path.is_file() else repo_root
    cfg = load_config(cfg_path if cfg_path.is_file() else None)

    if args.input:
        cfg["paths"]["raw_dirs"] = [args.input]
    if args.blanks:
        cfg["paths"]["blanks_dir"] = args.blanks
    if args.libraries:
        cfg["paths"]["reference_library"] = args.libraries
    if args.results:
        cfg["paths"]["results_dir"] = args.results
    if args.polarity:
        cfg["acquisition"]["polarity"] = args.polarity

    try:
        execute_pipeline(
            cfg,
            base_dir,
            sample_filter=args.sample,
            limit=args.limit,
            skip_convert=args.skip_convert,
            manifest_only=args.manifest_only,
        )
    except ValueError as exc:
        LOG.error("%s", exc)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
