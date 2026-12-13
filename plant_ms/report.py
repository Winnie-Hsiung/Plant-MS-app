#!/usr/bin/env python3
"""
Standalone Interactive HTML Report & Publication Figure Generator
=================================================================
Generates 7 dynamic SVG/PNG diagnostic figures, curated compound summary CSVs,
and a self-contained interactive HTML report from pipeline outputs:
  - sample_manifest.csv
  - all_ms2_features.csv (streamed in O(1) memory for 500 MB+ cohorts)
  - identifications.csv (Rank-1 matches classified into chemical classes & origin)
  - mirror_plots/ (*.png or *.svg)

Uses Python stdlib only (+ optional rsvg-convert for high-DPI PNG rendering).

CLI usage:
    python3 -m plant_ms.report --results results
"""

from __future__ import annotations

import argparse
import base64
import collections
import csv
import html
import json
import math
import random
import re
import shutil
import statistics
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# -----------------------------------------------------------------------------
# Curated Chemical Classification Map + Automated Fallback Classifier
# -----------------------------------------------------------------------------
CLASS_MAP: Dict[str, Tuple[str, str, str]] = {
    # Plasticizers & Phthalates
    "Diisobutyl phthalate": ("Diisobutyl phthalate (DiBP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Di-n-butyl phthalate": ("Dibutyl phthalate (DBP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Dibutyl phthalate": ("Dibutyl phthalate (DBP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Di(2-ethylhexyl)phthalate (DEHP)": ("Di(2-ethylhexyl) phthalate (DEHP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Di(2-ethylhexyl) phthalate": ("Di(2-ethylhexyl) phthalate (DEHP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Bis(2-ethylhexyl) phthalate": ("Di(2-ethylhexyl) phthalate (DEHP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Dimethyl phthalate": ("Dimethyl phthalate", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Diisononyl phthalate": ("Diisononyl phthalate (DiNP)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Didecyl phthalate": ("Didecyl phthalate", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Dioctyl Adipate": ("Dioctyl adipate (DEHA)", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Mono(2-ethylhexyl) adipate": ("Mono(2-ethylhexyl) adipate", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Tributyl citrate": ("Tributyl citrate", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Dibutyl maleate": ("Dibutyl maleate", "Contaminant / Background", "Phthalates & Plasticizers"),
    "Ethylene terephthalate cyclic trimer": ("PET cyclic trimer", "Contaminant / Background", "Phthalates & Plasticizers"),
    "AO1680": ("Tris(2,4-di-tert-butylphenyl) phosphate (AO1680)", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "3,5-Ditert-butyl-4-hydroxybenzaldehyde": ("3,5-Di-tert-butyl-4-hydroxybenzaldehyde", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Diphenylsulfone": ("Diphenylsulfone", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Benzophenone": ("Benzophenone", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Octyl-methoxycinnamate": ("Octyl methoxycinnamate", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Methylparaben": ("Methylparaben", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Contaminants septum vial Thermo C4000-53 and C4000-54 serie": ("Thermo septum vial contaminant", "Contaminant / Background", "Polymer Additives & UV/Vial"),
    "Erucamide": ("Erucamide (slip agent)", "Contaminant / Background", "Fatty Amides / Slip Agents"),
    "13-Docosenamide, (Z)-": ("Erucamide / (Z)-13-Docosenamide", "Contaminant / Background", "Fatty Amides / Slip Agents"),
    "Linoleamide": ("Linoleamide", "Contaminant / Background", "Fatty Amides / Slip Agents"),
    "Palmitic amide": ("Palmitamide", "Contaminant / Background", "Fatty Amides / Slip Agents"),

    # Surfactants & PEG / Glycol Ethers
    "2-(2-butoxyethoxy)ethanol": ("2-(2-Butoxyethoxy)ethanol", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "Hexaethylene glycol": ("Hexaethylene glycol (PEG-6)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "pentaethylene glycol": ("Pentaethylene glycol (PEG-5)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "Heptaethylene glycol": ("Heptaethylene glycol (PEG-7)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "Octaethylene glycol": ("Octaethylene glycol (PEG-8)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "nonaethylene glycol": ("Nonaethylene glycol (PEG-9)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "decaethylene glycol": ("Decaethylene glycol (PEG-10)", "Contaminant / Background", "Glycol Ethers & PEGs"),
    "Lauryldiethanolamine": ("Lauryldiethanolamine", "Contaminant / Background", "Surfactants & Detergents"),
    "Lauryl diethanolamide": ("Lauryl diethanolamide", "Contaminant / Background", "Surfactants & Detergents"),
    "cocoamidopropylbetaine": ("Cocamidopropyl betaine", "Contaminant / Background", "Surfactants & Detergents"),
    "Myristamidopropyl betaine": ("Myristamidopropyl betaine", "Contaminant / Background", "Surfactants & Detergents"),
    "N-Benzyldimethylstearyl ammonium": ("Stearalkonium (BAC-C18)", "Contaminant / Background", "Surfactants & Detergents"),
    "Hexadecyl-trimethylammonium": ("Cetrimonium (CTAB)", "Contaminant / Background", "Surfactants & Detergents"),
    "N,N-Dimethyldodecylamine N-oxide": ("Lauramine oxide (LDAO)", "Contaminant / Background", "Surfactants & Detergents"),
    "Triethylene Glycol Monododecyl Ether": ("Laureth-3 (C12E3)", "Contaminant / Background", "Surfactants & Detergents"),
    "C10-LAS (STANDARD MIX)": ("C10-LAS surfactant", "Contaminant / Background", "Surfactants & Detergents"),

    # Unannotated / Ambiguous / Library Artifacts
    "unknown": ("Unannotated library entry ('unknown')", "Ambiguous / Artifact", "Unannotated / Suspect Matches"),
    "cluster1": ("Unannotated library entry ('cluster1')", "Ambiguous / Artifact", "Unannotated / Suspect Matches"),
    "Canrenone": ("Canrenone (suspect bleed)", "Ambiguous / Artifact", "Unannotated / Suspect Matches"),
    "Clindamycin": ("Clindamycin (exogenous / suspect)", "Ambiguous / Artifact", "Unannotated / Suspect Matches"),
    "L-NORVALINE": ("L-Norvaline (Valine isomer)", "Ambiguous / Artifact", "Unannotated / Suspect Matches"),

    # Primary Plant Metabolites
    "VALINE": ("L-Valine", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "L-Valine": ("L-Valine", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "Phenylalanine": ("L-Phenylalanine", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "L-Tryptophan": ("L-Tryptophan", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "Tryptophan": ("L-Tryptophan", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "Isoleucine": ("Isoleucine / Leucine", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "Lysine": ("L-Lysine", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "glutamate": ("L-Glutamic acid", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "L-(+)-Glutamic acid": ("L-Glutamic acid", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "L-Aspartic acid": ("L-Aspartic acid", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "UROCANATE": ("Urocanic acid", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "GAMMA-AMINOBUTYRATE": ("GABA (gamma-Aminobutyrate)", "Plant Primary Metabolite", "Amino Acids & Derivatives"),
    "Malic acid": ("Malic acid", "Plant Primary Metabolite", "Organic Acids"),
    "D-Gluconic acid": ("D-Gluconic acid", "Plant Primary Metabolite", "Organic Acids"),
    "Erythronic acid": ("Erythronic acid", "Plant Primary Metabolite", "Organic Acids"),
    "ADIPATE": ("Adipic acid", "Plant Primary Metabolite", "Organic Acids"),
    "SEBACATE": ("Sebacic acid", "Plant Primary Metabolite", "Organic Acids"),
    "fructose": ("Fructose / Hexose", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Trehalose": ("Trehalose / Disaccharide", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "D-MANNOSAMINE": ("D-Mannosamine / Hexosamine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Guanine": ("Guanine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Cytidine": ("Cytidine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Adenosine": ("Adenosine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Guanosine": ("Guanosine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "Uridine": ("Uridine", "Plant Primary Metabolite", "Carbohydrates & Nucleobases"),
    "MG(16:0/0:0/0:0)": ("1-Monopalmitin MG(16:0)", "Plant Primary Metabolite", "Lipids & Oxylipins"),

    # Plant Secondary / Specialized Metabolites
    "NP-000004(11)": ("Apigenin C-hex-C-pen (Schaftoside)", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "NP-000002(10)": ("Apigenin 6,8-di-C-glu (Vicenin-2)", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Feruloyl Hexoside (isomer of 847)": ("Feruloyl hexoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Coumaroyl Hexoside (isomer of 691, 692)": ("Coumaroyl hexoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "4-O-Glucopyranosyl cinnamate": ("4-O-Glucopyranosyl cinnamate", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Benzoic acid + 1O, 1MeO, O-Hex": ("Vanillic acid O-hexoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Benzoic acid + 2O, O-Hex": ("Dihydroxybenzoic acid O-hexoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Salicylic acid": ("Salicylic acid", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Vanillin": ("Vanillin", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Phenylmethyl-glucopyranoside": ("Benzyl beta-D-glucopyranoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Benzyl alcohol + Hex-Pen": ("Benzyl alcohol hexose-pentoside", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "[6]-Gingerol": ("[6]-Gingerol", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "(6)-Gingerol": ("[6]-Gingerol", "Plant Secondary Metabolite", "Flavonoids & Phenolics"),
    "Trigonelline": ("Trigonelline", "Plant Secondary Metabolite", "Alkaloids & Indoles"),
    "Skimmianine": ("Skimmianine", "Plant Secondary Metabolite", "Alkaloids & Indoles"),
    "berberine": ("Berberine", "Plant Secondary Metabolite", "Alkaloids & Indoles"),
    "Indigo": ("Indigo", "Plant Secondary Metabolite", "Alkaloids & Indoles"),
    "(10E,15E)-9,12,13-trihydroxyoctadeca-10,15-dienoic acid": ("9,12,13-TriHODE (oxylipin)", "Plant Secondary Metabolite", "Lipids & Oxylipins"),
    "FA 18:1+3O": ("Trihydroxy-C18:1 FA (FA 18:1+3O)", "Plant Secondary Metabolite", "Lipids & Oxylipins"),
    "FA 18:3+2O": ("Dihydroxy-C18:3 FA (FA 18:3+2O)", "Plant Secondary Metabolite", "Lipids & Oxylipins"),
    "(-)-β-Pinene": ("(-)-beta-Pinene (monoterpene)", "Plant Secondary Metabolite", "Terpenoids & Endophytic NPs"),
    "Asperphenamate": ("Asperphenamate (dipeptide ester)", "Plant Secondary Metabolite", "Terpenoids & Endophytic NPs"),
    "Austinoneol": ("Austinoneol (meroterpenoid)", "Plant Secondary Metabolite", "Terpenoids & Endophytic NPs"),
}

_ADDUCT_RE = re.compile(
    r"\s+(?:2?M[+\-][A-Za-z0-9+\-]+|M[+\-]|\[M[^\]]*\][+\-]?)$",
    re.IGNORECASE,
)
_EV_RE = re.compile(r"\s*[-–]\s*\d+(?:\.\d+)?\s*eV\b.*$", re.IGNORECASE)


def normalize_compound_name(raw_name: str) -> str:
    s = raw_name.strip().strip('"').strip("'").strip()
    s = _ADDUCT_RE.sub("", s).strip()
    s = _EV_RE.sub("", s).strip()
    s = _ADDUCT_RE.sub("", s).strip()
    s = s.strip('"').strip("'").strip()
    return s or raw_name.strip()


_CLASS_LOOKUP_LOWER: Dict[str, Tuple[str, str, str]] = {}
for _k, _v in CLASS_MAP.items():
    _CLASS_LOOKUP_LOWER[_k.lower()] = _v
    _CLASS_LOOKUP_LOWER[normalize_compound_name(_k).lower()] = _v

_CLASSIFY_CACHE: Dict[str, Tuple[str, str, str]] = {}


def classify_compound(raw_name: str) -> Tuple[str, str, str]:
    """Return (canonical_name, origin, chemical_class) for any library match without KeyError."""
    cached = _CLASSIFY_CACHE.get(raw_name)
    if cached is not None:
        return cached

    if raw_name in CLASS_MAP:
        res = CLASS_MAP[raw_name]
        _CLASSIFY_CACHE[raw_name] = res
        return res

    norm = normalize_compound_name(raw_name)
    hit = _CLASS_LOOKUP_LOWER.get(raw_name.lower()) or _CLASS_LOOKUP_LOWER.get(norm.lower())
    if hit is not None:
        _CLASSIFY_CACHE[raw_name] = hit
        return hit

    low = norm.lower()
    pretty = norm.capitalize() if norm.isupper() and len(norm) > 4 else norm

    if any(k in low for k in ("unknown", "cluster", "artifact", "spectral match", "blank")):
        res = (pretty, "Ambiguous / Artifact", "Unannotated / Suspect Matches")
    elif any(k in low for k in ("phthalate", "adipate", "terephthalate", "tributyl citrate", "dibutyl maleate")):
        res = (pretty, "Contaminant / Background", "Phthalates & Plasticizers")
    elif any(k in low for k in ("ethylene glycol", "butoxyethoxy", "peg-", "polyethylene", "triethylene glycol", "tetraethylene")):
        res = (pretty, "Contaminant / Background", "Glycol Ethers & PEGs")
    elif any(k in low for k in ("betaine", "ammonium", "diethanolam", "lauramine", "laureth", "sulfonate", "sulfate", "las ", "dodecyl", "cetrimonium", "benzalkonium", "surfactant")):
        res = (pretty, "Contaminant / Background", "Surfactants & Detergents")
    elif any(k in low for k in ("erucamide", "oleamide", "palmitamide", "linoleamide", "stearamide", "docosenamide", "octadecenamide")):
        res = (pretty, "Contaminant / Background", "Fatty Amides / Slip Agents")
    elif any(k in low for k in ("contaminant", "septum", "benzophenone", "paraben", "siloxane", "diphenylsulfone", "bht", "irgafos", "irganox", "phosphate", "acrylate", "acryloyl")):
        res = (pretty, "Contaminant / Background", "Polymer Additives & UV/Vial")
    elif any(k in low for k in (
        "cytidine", "adenosine", "guanosine", "uridine", "inosine", "thymidine", "adenine",
        "guanine", "cytosine", "uracil", "xanthine", "hypoxanthine", "glucose", "fructose",
        "sucrose", "trehalose", "maltose", "raffinose", "galactose", "mannose", "ribose",
        "hexose", "disaccharide", "trisaccharide", "mannosamine", "glucosamine", "inositol", "sorbitol", "mannitol"
    )):
        res = (pretty, "Plant Primary Metabolite", "Carbohydrates & Nucleobases")
    elif any(k in low for k in (
        "alanine", "arginine", "asparagine", "aspartic", "aspartate", "cysteine", "glutamic",
        "glutamate", "glutamine", "glycine", "histidine", "isoleucine", "leucine", "lysine",
        "methionine", "phenylalanine", "proline", "serine", "threonine", "tryptophan", "tyrosine",
        "valine", "ornithine", "citrulline", "carnitine", "choline", "aminobutyrate", "gaba",
        "pipecolic", "pyroglutamic", "urocan"
    )):
        res = (pretty, "Plant Primary Metabolite", "Amino Acids & Derivatives")
    elif any(k in low for k in (
        "malic acid", "citric acid", "isocitric", "succinic", "fumaric", "quinic", "shikimic",
        "gluconic", "glucuronic", "galacturonic", "citramalic", "tartaric", "oxalic", "aconitic",
        "malonic", "glutaric", "adipic", "sebacic", "azelaic", "suberic", "glyceric", "lactic",
        "pyruvic", "ketoglutaric", "erythronic"
    )):
        res = (pretty, "Plant Primary Metabolite", "Organic Acids")
    elif any(k in low for k in (
        "catechin", "epicatechin", "quercetin", "kaempferol", "apigenin", "luteolin", "rutin",
        "naringenin", "hesperetin", "myricetin", "isorhamnetin", "vitexin", "orientin", "schaftoside",
        "vicenin", "baicalein", "chrysin", "genistein", "daidzein", "flavon", "flavan", "chalcone",
        "anthocyan", "cyanidin", "delphinidin", "coumar", "ferul", "caffe", "sinap", "chlorogen",
        "cinnam", "benzoic", "gallic", "gallate", "vanill", "syring", "salicyl", "protocatechu",
        "hydroxybenz", "resveratrol", "stilbene", "lignan", "pinoresinol", "secoisolariciresinol",
        "curcumin", "gingerol", "shogaol", "xanthone", "mangiferin", "tannin", "ellagic", "phenolic",
        "glucopyranosyl", "glucoside", "hexoside", "rhamnoside", "rutinoside", "galactoside"
    )):
        res = (pretty, "Plant Secondary Metabolite", "Flavonoids & Phenolics")
    elif any(k in low for k in (
        "alkaloid", "berberine", "palmatine", "coptisine", "trigonelline", "caffeine", "theobromine",
        "theophylline", "nicotine", "atropine", "scopolamine", "quinine", "strychnine", "reserpine",
        "nuciferine", "scoulerine", "isocorydin", "magnoflorine", "skimmianine", "indigo", "indole",
        "carboline", "harman", "harmine", "piperidine", "pyridine", "quinoline", "isoquinoline",
        "purine", "serotonin", "tryptamine", "tyramine", "hordenine", "synephrine", "capsaicin", "piperine"
    )):
        res = (pretty, "Plant Secondary Metabolite", "Alkaloids & Indoles")
    elif any(k in low for k in (
        "terpen", "pinene", "limonene", "linalool", "geraniol", "nerolidol", "farnesol", "caryophyllene",
        "humulene", "costunolide", "parthenolide", "artemisinin", "abscisic", "gibberell", "ursolic",
        "oleanolic", "betulinic", "asiatic", "madecassic", "glycyrrhiz", "ginsenoside", "saponin",
        "sterol", "sitosterol", "stigmasterol", "campesterol", "caroten", "lutein", "zeaxanthin",
        "menthol", "camphor", "borneol", "eucalyptol", "thymol", "carvacrol", "iridoid", "loganin",
        "geniposide", "aucubin", "catalpol", "sweroside", "androgra", "tanshinone", "curdione", "zerumbone"
    )):
        res = (pretty, "Plant Secondary Metabolite", "Terpenoids & Endophytic NPs")
    elif any(k in low for k in (
        "phosphocholine", "phosphoethanolamine", "lysopc", "lyso", "pc(", "pe(", "mg(", "dg(", "tg(",
        "cer(", "fa ", "fatty acid", "linoleic", "linolenic", "oleic", "palmitic", "stearic",
        "arachidonic", "octadecadienoic", "octadecatrienoic", "octadecenoic", "hexadecanoic",
        "trihydroxyoctadeca", "dihydroxyoctadeca", "hydroxyoctadeca", "oxylipin", "jasmon",
        "sphingos", "phytosphing", "ceramide", "glycerophospho", "monopalmitin", "monoolein"
    )):
        res = (pretty, "Plant Secondary Metabolite", "Lipids & Oxylipins")
    else:
        res = (pretty, "Plant Secondary Metabolite", "Other Annotated Metabolites")

    _CLASSIFY_CACHE[raw_name] = res
    return res


COLORS = {
    "Plant Secondary Metabolite": "#0F766E",
    "Plant Primary Metabolite": "#16A34A",
    "Contaminant / Background": "#E11D48",
    "Ambiguous / Artifact": "#D97706",
    "positive": "#2563EB",
    "negative": "#DC2626",
    "unknown": "#CBD5E1",
    "bg": "#FFFFFF",
    "panel_bg": "#F8FAFC",
    "grid": "#E2E8F0",
    "text": "#0F172A",
    "muted": "#475569",
    "border": "#CBD5E1",
}

FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"


def _esc(s) -> str:
    return html.escape(str(s), quote=True)


def _nice_ceil(val: float, n_ticks: int = 5) -> Tuple[float, List[float]]:
    if val <= 0:
        return float(n_ticks), [float(i) for i in range(n_ticks + 1)]
    raw_step = val / max(1, n_ticks)
    mag = 10 ** math.floor(math.log10(raw_step))
    step = mag
    for mult in (1, 2, 2.5, 5, 10):
        step = mult * mag
        if step * n_ticks >= val:
            break
    top = step * math.ceil(val / step)
    ticks = []
    cur = 0.0
    while cur <= top + 1e-9:
        ticks.append(round(cur, 6))
        cur += step
    return top, ticks


def _fmt_num(v: float) -> str:
    if v >= 1_000_000:
        return f"{v/1_000_000:.1f}M"
    if v >= 10_000:
        return f"{v/1_000:.0f}k"
    if v >= 1_000 and v == int(v):
        return f"{int(v):,}"
    return f"{int(v)}" if v == int(v) else f"{v:.1f}"


def _svg_header(w: int, h: int) -> str:
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
  <defs>
    <style>
      text {{ font-family: {FONT}; fill: {COLORS["text"]}; }}
      .title {{ font-size: 19px; font-weight: 700; fill: #0F172A; }}
      .subtitle {{ font-size: 12.5px; font-weight: 400; fill: #475569; }}
      .panel-title {{ font-size: 14.5px; font-weight: 700; fill: #0F172A; }}
      .axis-label {{ font-size: 12px; font-weight: 600; fill: #334155; }}
      .tick {{ font-size: 11px; fill: #475569; }}
      .val-label {{ font-size: 10.5px; font-weight: 600; fill: #1E293B; }}
    </style>
  </defs>
  <rect width="{w}" height="{h}" fill="{COLORS["bg"]}" rx="0"/>
'''


def _lib_source(lid: str, src_col: str = "") -> str:
    if src_col:
        return src_col
    if lid.startswith("CCMSLIB"):
        return "GNPS (CCMSLIB)"
    if lid.startswith("MSBNK-"):
        parts = lid.split("-")
        return f"MassBank: {parts[1]}" if len(parts) > 1 else "MassBank"
    return "Other"


def _save_fig(fig_dir: Path, name: str, svg_content: str, scale: float = 2.0) -> Path:
    svg_path = fig_dir / f"{name}.svg"
    png_path = fig_dir / f"{name}.png"
    svg_path.write_text(svg_content, encoding="utf-8")
    rsvg = shutil.which("rsvg-convert") or (
        "/opt/homebrew/bin/rsvg-convert" if Path("/opt/homebrew/bin/rsvg-convert").exists() else None
    )
    if rsvg:
        try:
            subprocess.run([rsvg, "-z", str(scale), "-o", str(png_path), str(svg_path)], check=True)
            return png_path
        except Exception:
            pass
    return svg_path


def _img_to_data_uri(path: Path) -> str:
    if path.is_file():
        b64 = base64.b64encode(path.read_bytes()).decode("ascii")
        mime = "image/svg+xml" if path.suffix.lower() == ".svg" else "image/png"
        return f"data:{mime};base64,{b64}"
    alt = path.with_suffix(".svg" if path.suffix.lower() == ".png" else ".png")
    if alt.is_file():
        b64 = base64.b64encode(alt.read_bytes()).decode("ascii")
        mime = "image/svg+xml" if alt.suffix.lower() == ".svg" else "image/png"
        return f"data:{mime};base64,{b64}"
    return ""


def generate_report(results_dir: Path, report_dir: Optional[Path] = None) -> Path:
    """
    Generate curated CSVs, 7 SVG/PNG diagnostic figures, and a standalone interactive
    HTML report in <report_dir>/identification_report.html.
    """
    results_dir = Path(results_dir).resolve()
    report_dir = Path(report_dir).resolve() if report_dir else (results_dir / "report")
    fig_dir = report_dir / "figures"
    report_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    manifest_path = results_dir / "sample_manifest.csv"
    features_path = results_dir / "all_ms2_features.csv"
    ids_path = results_dir / "identifications.csv"

    manifest = []
    if manifest_path.is_file():
        with manifest_path.open(newline="", encoding="utf-8") as f:
            manifest = list(csv.DictReader(f))

    rng = random.Random(42)
    N_RT_BINS = 14
    BIN_W_MIN = 2.5
    feat_total = 0
    feat_pos = 0
    feat_neg = 0
    feat_unknown = 0
    bin_total_ms2 = [0] * N_RT_BINS
    unk_sample: List[Tuple[float, float]] = []
    UNK_SAMPLE_MAX = 3000
    unk_seen_in_box = 0
    analyzed_sample_ids = set()

    if features_path.is_file():
        with features_path.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                feat_total += 1
                analyzed_sample_ids.add(row["sample_id"])
                pol = row.get("polarity", "")
                if pol == "positive":
                    feat_pos += 1
                elif pol == "negative":
                    feat_neg += 1
                rt_m = float(row.get("rt_min") or 0.0)
                bi = min(N_RT_BINS - 1, max(0, int(rt_m / BIN_W_MIN)))
                bin_total_ms2[bi] += 1
                if row.get("status") == "unknown":
                    feat_unknown += 1
                    mz_v = float(row.get("precursor_mz") or 0.0)
                    if 80.0 <= mz_v <= 720.0 and 0.0 <= rt_m <= 36.0:
                        unk_seen_in_box += 1
                        if len(unk_sample) < UNK_SAMPLE_MAX:
                            unk_sample.append((rt_m, mz_v))
                        else:
                            j = rng.randrange(unk_seen_in_box)
                            if j < UNK_SAMPLE_MAX:
                                unk_sample[j] = (rt_m, mz_v)

    rank1: List[dict] = []
    if ids_path.is_file():
        with ids_path.open(newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r.get("rank") != "1":
                    continue
                cname, origin, cclass = classify_compound(r["compound_name"])
                rank1.append({
                    "feature_id": r["feature_id"],
                    "sample_id": r["sample_id"],
                    "family": r.get("family", ""),
                    "species": r.get("species", ""),
                    "polarity": r.get("polarity", "unknown"),
                    "compound_name": r["compound_name"],
                    "canonical_name": cname,
                    "origin": origin,
                    "chem_class": cclass,
                    "rt_min": float(r["rt_sec"]) / 60.0,
                    "score_f": float(r["cosine_score"]),
                    "ppm_f": float(r["precursor_ppm_error"]),
                    "peaks_i": int(r["matched_peaks"]),
                    "mz_f": float(r["query_precursor_mz"]),
                    "int_f": float(r["precursor_intensity"]),
                    "formula": r.get("formula", ""),
                    "inchikey": r.get("inchikey", ""),
                    "library_id": r.get("library_id", ""),
                    "lib_src": _lib_source(r.get("library_id", ""), r.get("library_source", "")),
                })

    canon = collections.defaultdict(list)
    for r in rank1:
        canon[r["canonical_name"]].append(r)

    canon_summary = []
    for cname, rows in canon.items():
        best = max(rows, key=lambda x: x["score_f"])
        pols = sorted(set(x["polarity"] for x in rows))
        pol_tag = "+/-" if ("positive" in pols and "negative" in pols) else ("+" if "positive" in pols else "-")
        canon_summary.append({
            "canonical_name": cname,
            "origin": best["origin"],
            "chem_class": best["chem_class"],
            "n_features": len(rows),
            "n_samples": len(set(x["sample_id"] for x in rows)),
            "n_species": len(set(x["species"] for x in rows if x["species"])),
            "best_cosine": best["score_f"],
            "best_peaks": best["peaks_i"],
            "best_ppm": best["ppm_f"],
            "best_mz": best["mz_f"],
            "best_rt_min": best["rt_min"],
            "rt_min_lo": min(x["rt_min"] for x in rows),
            "rt_min_hi": max(x["rt_min"] for x in rows),
            "rt_span_min": max(x["rt_min"] for x in rows) - min(x["rt_min"] for x in rows),
            "max_intensity": max(x["int_f"] for x in rows),
            "sum_intensity": sum(x["int_f"] for x in rows),
            "polarities": pol_tag,
            "formula": next((x["formula"] for x in rows if x["formula"]), ""),
            "inchikey": next((x["inchikey"] for x in rows if x["inchikey"] and x["inchikey"] != "N/A"), ""),
            "best_library_id": best["library_id"],
            "best_feature_id": best["feature_id"],
        })

    n_analyzed = len(analyzed_sample_ids)
    n_manifest = max(len(manifest), n_analyzed)
    n_families = len(set(r.get("family", "") for r in manifest if r.get("family")))
    n_genera = len(set(r.get("genus", "") for r in manifest if r.get("genus")))
    n_species_total = len(set(r.get("species", "") for r in manifest if r.get("species")))
    n_blanks = sum(1 for r in manifest if str(r.get("is_blank", "")).lower() == "true")

    id_pos = sum(1 for r in rank1 if r["polarity"] == "positive")
    id_neg = sum(1 for r in rank1 if r["polarity"] == "negative")
    id_tot = len(rank1)
    feat_counts = collections.Counter(r["origin"] for r in rank1)
    comp_counts = collections.Counter(c["origin"] for c in canon_summary)
    plant_only = [c for c in canon_summary if c["origin"].startswith("Plant")]
    n_dual_pol_plant = sum(1 for c in plant_only if c["polarities"] == "+/-")
    med_cosine = statistics.median(r["score_f"] for r in rank1) if rank1 else 0.0
    med_abs_ppm = statistics.median(abs(r["ppm_f"]) for r in rank1) if rank1 else 0.0
    pct_within_5ppm = (sum(1 for r in rank1 if abs(r["ppm_f"]) <= 5.0) / id_tot * 100.0) if id_tot else 0.0
    med_peaks = int(statistics.median(r["peaks_i"] for r in rank1)) if rank1 else 0
    max_peaks = max((r["peaks_i"] for r in rank1), default=0)

    if n_analyzed == 1:
        sample_one = next(iter(analyzed_sample_ids))
        sp_one = next((r["species"] for r in rank1 if r["species"]), sample_one)
        cohort_title = f"{sp_one} ({sample_one})" if sp_one != sample_one else sample_one
    elif n_families > 0:
        cohort_title = f"Metabolomics Cohort ({n_analyzed} Samples, {n_species_total} Species, {n_families} Families)"
    else:
        cohort_title = f"LC-MS/MS Metabolomics Cohort ({n_analyzed} Sample(s))"

    # Export curated CSV tables
    if canon_summary:
        cols = list(canon_summary[0].keys())
        with (report_dir / "curated_canonical_compounds.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            for row in sorted(canon_summary, key=lambda x: (x["origin"], -x["n_samples"], -x["best_cosine"])):
                w.writerow(row)
        with (report_dir / "curated_plant_metabolites.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            for row in sorted(plant_only, key=lambda x: (-x["n_samples"], -x["best_cosine"])):
                w.writerow(row)

    # --- Figure 1: Overview & Origin ---
    def make_fig1() -> Path:
        W, H = 1220, 500
        s = [_svg_header(W, H)]
        s.append(f'<text x="36" y="38" class="title">Figure 1. MS2 Annotation Coverage &amp; Origin Breakdown — {_esc(cohort_title)}</text>')
        s.append(f'<text x="36" y="58" class="subtitle">{feat_total:,} cleaned MS2 features | {id_tot:,} Rank-1 library matches | {len(canon_summary):,} unique canonical compounds</text>')

        px, py, pw, ph = 36, 82, 540, 385
        s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{px+20}" y="{py+30}" class="panel-title">A. Feature Identification Rate by Ionization Polarity</text>')
        pol_data = [
            ("ESI Positive (+)", feat_pos, id_pos, COLORS["positive"]),
            ("ESI Negative (-)", feat_neg, id_neg, COLORS["negative"]),
            ("Combined Total", feat_total, id_tot, "#334155"),
        ]
        bx0, bw_max = px + 145, 310
        max_tot, ticks_a = _nice_ceil(max(1, feat_total), 4)
        for idx, (label, tot, ident, col) in enumerate(pol_data):
            cy = py + 82 + idx * 92
            s.append(f'<text x="{bx0-12}" y="{cy+16}" text-anchor="end" class="axis-label">{_esc(label)}</text>')
            w_tot = (tot / max_tot) * bw_max
            w_id = max(4, (ident / max_tot) * bw_max) if ident > 0 else 0
            s.append(f'<rect x="{bx0}" y="{cy}" width="{w_tot:.1f}" height="28" rx="4" fill="#E2E8F0"/>')
            s.append(f'<rect x="{bx0}" y="{cy}" width="{w_id:.1f}" height="28" rx="4" fill="{col}"/>')
            pct = (ident / tot * 100.0) if tot else 0.0
            s.append(f'<text x="{bx0 + w_tot + 8:.1f}" y="{cy+19}" class="val-label">{_fmt_num(tot)} MS2</text>')
            s.append(f'<text x="{bx0}" y="{cy+46}" class="tick"><tspan font-weight="700" fill="{col}">{ident:,} identified ({pct:.2f}%)</tspan>  |  {max(0, tot-ident):,} unknowns</text>')

        ay = py + 345
        s.append(f'<line x1="{bx0}" y1="{ay}" x2="{bx0+bw_max}" y2="{ay}" stroke="#94A3B8" stroke-width="1"/>')
        for tick_v in ticks_a:
            tx = bx0 + (tick_v / max_tot) * bw_max
            s.append(f'<line x1="{tx:.1f}" y1="{ay}" x2="{tx:.1f}" y2="{ay+5}" stroke="#94A3B8" stroke-width="1"/>')
            s.append(f'<text x="{tx:.1f}" y="{ay+20}" text-anchor="middle" class="tick">{_fmt_num(tick_v)}</text>')

        rx, ry, rw, rh = 604, 82, 580, 385
        s.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{rx+20}" y="{ry+30}" class="panel-title">B. Biological Metabolites vs. Background Contaminants</text>')
        origins = ["Plant Secondary Metabolite", "Plant Primary Metabolite", "Ambiguous / Artifact", "Contaminant / Background"]
        int_sums = collections.defaultdict(float)
        for r in rank1:
            int_sums[r["origin"]] += r["int_f"]
        tot_int = sum(int_sums.values()) or 1.0
        metrics = [
            (f"Matched Features\n(n = {id_tot:,})", {o: feat_counts[o] / max(1, id_tot) * 100 for o in origins}),
            (f"Unique Compounds\n(n = {len(canon_summary):,})", {o: comp_counts[o] / max(1, len(canon_summary)) * 100 for o in origins}),
            (f"Total MS1 Intensity\n(sum = {tot_int:.1e})", {o: int_sums[o] / tot_int * 100 for o in origins}),
        ]
        sx0, sw_max = rx + 148, 404
        for idx, (mlab, pcts) in enumerate(metrics):
            cy = ry + 75 + idx * 78
            lines = mlab.split("\n")
            s.append(f'<text x="{sx0-12}" y="{cy+15}" text-anchor="end" class="axis-label">{_esc(lines[0])}</text>')
            s.append(f'<text x="{sx0-12}" y="{cy+31}" text-anchor="end" class="tick">{_esc(lines[1])}</text>')
            cur_x = sx0
            for o in origins:
                p = pcts[o]
                seg_w = (p / 100.0) * sw_max
                s.append(f'<rect x="{cur_x:.1f}" y="{cy}" width="{seg_w:.1f}" height="38" fill="{COLORS[o]}" stroke="#FFFFFF" stroke-width="1.2"/>')
                if seg_w >= 40:
                    s.append(f'<text x="{cur_x + seg_w/2:.1f}" y="{cy+23}" text-anchor="middle" style="font-size:11px;font-weight:700;fill:#FFFFFF;">{p:.1f}%</text>')
                elif seg_w >= 20:
                    s.append(f'<text x="{cur_x + seg_w/2:.1f}" y="{cy+23}" text-anchor="middle" style="font-size:9.5px;font-weight:700;fill:#FFFFFF;">{p:.0f}%</text>')
                cur_x += seg_w

        ay2 = ry + 305
        s.append(f'<line x1="{sx0}" y1="{ay2}" x2="{sx0+sw_max}" y2="{ay2}" stroke="#94A3B8" stroke-width="1"/>')
        for pv in [0, 25, 50, 75, 100]:
            tx = sx0 + (pv / 100.0) * sw_max
            s.append(f'<line x1="{tx:.1f}" y1="{ay2}" x2="{tx:.1f}" y2="{ay2+5}" stroke="#94A3B8" stroke-width="1"/>')
            s.append(f'<text x="{tx:.1f}" y="{ay2+19}" text-anchor="middle" class="tick">{pv}%</text>')

        leg_items = [
            (f"Plant Secondary ({comp_counts['Plant Secondary Metabolite']:,} comp / {feat_counts['Plant Secondary Metabolite']:,} feat)", "Plant Secondary Metabolite"),
            (f"Plant Primary ({comp_counts['Plant Primary Metabolite']:,} comp / {feat_counts['Plant Primary Metabolite']:,} feat)", "Plant Primary Metabolite"),
            (f"Ambiguous / Artifact ({comp_counts['Ambiguous / Artifact']:,} comp / {feat_counts['Ambiguous / Artifact']:,} feat)", "Ambiguous / Artifact"),
            (f"Contaminant / Bleed ({comp_counts['Contaminant / Background']:,} comp / {feat_counts['Contaminant / Background']:,} feat)", "Contaminant / Background"),
        ]
        for i, (txt, key) in enumerate(leg_items):
            lx = rx + 20 + (i % 2) * 282
            ly = ry + 344 + (i // 2) * 22
            s.append(f'<rect x="{lx}" y="{ly-10}" width="12" height="12" rx="2" fill="{COLORS[key]}"/>')
            s.append(f'<text x="{lx+17}" y="{ly}" style="font-size:10px;fill:#334155;">{_esc(txt)}</text>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig1_overview_and_origin", "\n".join(s))

    # --- Figure 2: Chemical Class Breakdown ---
    def make_fig2() -> Path:
        cls_feat = collections.Counter(r["chem_class"] for r in rank1)
        cls_comp = collections.Counter(c["chem_class"] for c in canon_summary)
        cls_origin = {c["chem_class"]: c["origin"] for c in canon_summary}
        group_order = {"Plant Secondary Metabolite": 0, "Plant Primary Metabolite": 1, "Ambiguous / Artifact": 2, "Contaminant / Background": 3}
        classes = sorted(cls_feat.keys(), key=lambda cl: (group_order.get(cls_origin.get(cl, ""), 9), -cls_comp[cl], -cls_feat[cl]))
        row_h = 31
        box_h = max(240, 74 + len(classes) * row_h)
        W, H = 1220, box_h + 138
        s = [_svg_header(W, H)]
        s.append(f'<text x="36" y="38" class="title">Figure 2. Identification Breakdown Across {len(classes)} Chemical Classes</text>')
        s.append('<text x="36" y="58" class="subtitle">Total matched MS2 features (left) versus deduplicated unique canonical compounds (right)</text>')
        s.append(f'<rect x="36" y="78" width="1148" height="{box_h}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        left_x0, left_w = 278, 390
        right_x0, right_w = 800, 320
        max_f, ticks_f = _nice_ceil(max(cls_feat.values(), default=10), 5)
        max_c, ticks_c = _nice_ceil(max(cls_comp.values(), default=10), 5)
        s.append(f'<text x="{left_x0}" y="106" class="panel-title">Matched MS2 Features (n = {id_tot:,})</text>')
        s.append(f'<text x="{right_x0}" y="106" class="panel-title">Unique Canonical Compounds (n = {len(canon_summary):,})</text>')
        y_start = 124
        for fv in ticks_f:
            gx = left_x0 + (fv / max_f) * left_w
            s.append(f'<line x1="{gx:.1f}" y1="{y_start-6}" x2="{gx:.1f}" y2="{y_start + max(1,len(classes))*row_h}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{gx:.1f}" y="{y_start + max(1,len(classes))*row_h + 18}" text-anchor="middle" class="tick">{_fmt_num(fv)}</text>')
        for cv in ticks_c:
            gx = right_x0 + (cv / max_c) * right_w
            s.append(f'<line x1="{gx:.1f}" y1="{y_start-6}" x2="{gx:.1f}" y2="{y_start + max(1,len(classes))*row_h}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{gx:.1f}" y="{y_start + max(1,len(classes))*row_h + 18}" text-anchor="middle" class="tick">{_fmt_num(cv)}</text>')
        prev_grp = None
        for idx, cl in enumerate(classes):
            cy = y_start + idx * row_h
            orig = cls_origin[cl]
            col = COLORS[orig]
            if prev_grp is not None and orig != prev_grp:
                s.append(f'<line x1="56" y1="{cy-3}" x2="1164" y2="{cy-3}" stroke="#CBD5E1" stroke-dasharray="4,3" stroke-width="1"/>')
            prev_grp = orig
            s.append(f'<text x="{left_x0-12}" y="{cy+17}" text-anchor="end" style="font-size:12px;font-weight:600;fill:#1E293B;">{_esc(cl)}</text>')
            nf = cls_feat[cl]
            bw_f = (nf / max_f) * left_w
            s.append(f'<rect x="{left_x0}" y="{cy+3}" width="{bw_f:.1f}" height="20" rx="3" fill="{col}" fill-opacity="0.88"/>')
            s.append(f'<text x="{left_x0 + bw_f + 6:.1f}" y="{cy+17}" class="val-label">{nf:,} ({nf/max(1,id_tot)*100:.1f}%)</text>')
            nc = cls_comp[cl]
            bw_c = (nc / max_c) * right_w
            s.append(f'<rect x="{right_x0}" y="{cy+3}" width="{bw_c:.1f}" height="20" rx="3" fill="{col}" fill-opacity="0.55" stroke="{col}" stroke-width="1.2"/>')
            s.append(f'<text x="{right_x0 + bw_c + 6:.1f}" y="{cy+17}" class="val-label">{nc:,}</text>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig2_chemical_classes_bar", "\n".join(s))

    # --- Figure 3: Top Compounds ---
    def make_fig3() -> Path:
        W, H = 1280, 720
        s = [_svg_header(W, H)]
        s.append('<text x="36" y="38" class="title">Figure 3. Highest-Confidence Metabolites vs. Most Frequently Triggered Compounds</text>')
        s.append('<text x="36" y="58" class="subtitle">Left: Top 20 endogenous metabolites ranked by cosine score | Right: Top 15 compounds by matched MS2 feature count</text>')

        lx, ly, lw, lh = 36, 78, 635, 592
        s.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{lx+18}" y="{ly+28}" class="panel-title">A. Top 20 Endogenous Metabolites (Best Cosine Score)</text>')
        top_plant = sorted(plant_only, key=lambda x: (-x["best_cosine"], -x["n_samples"], -x["best_peaks"]))[:20]
        bx0, bw_max = lx + 258, 235
        y0, rh = ly + 46, 24.5
        for sv in [0.70, 0.80, 0.90, 1.00]:
            gx = bx0 + ((sv - 0.70) / 0.30) * bw_max
            s.append(f'<line x1="{gx:.1f}" y1="{y0-4}" x2="{gx:.1f}" y2="{y0 + 20*rh}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{gx:.1f}" y="{y0 + 20*rh + 18}" text-anchor="middle" class="tick">{sv:.2f}</text>')
        for idx, c in enumerate(top_plant):
            cy = y0 + idx * rh
            col = COLORS[c["origin"]]
            name = c["canonical_name"][:31] + "..." if len(c["canonical_name"]) > 33 else c["canonical_name"]
            s.append(f'<text x="{bx0-10}" y="{cy+15}" text-anchor="end" style="font-size:11px;font-weight:600;fill:#1E293B;">{_esc(name)}</text>')
            w = max(4, ((c["best_cosine"] - 0.70) / 0.30) * bw_max)
            s.append(f'<rect x="{bx0}" y="{cy+3}" width="{w:.1f}" height="16" rx="3" fill="{col}" fill-opacity="0.88"/>')
            extra = f"{c['n_samples']}s" if n_analyzed > 1 else f"{c['best_rt_min']:.1f}m"
            s.append(f'<text x="{bx0 + w + 6:.1f}" y="{cy+15}" style="font-size:10px;font-weight:600;fill:#1E293B;">{c["best_cosine"]:.3f} [{c["polarities"]}] {extra}</text>')

        rx, ry, rw, rh_box = 692, 78, 552, 592
        s.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh_box}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{rx+18}" y="{ry+28}" class="panel-title">B. Top 15 Most Frequently Matched Compounds</text>')
        top_freq = sorted(canon_summary, key=lambda x: (-x["n_features"], -x["n_samples"]))[:15]
        rbx0, rbw_max = rx + 206, 210
        ry0, rrh = ry + 50, 32.0
        max_nf, ticks_nf = _nice_ceil(max((c["n_features"] for c in top_freq), default=10), 4)
        for fv in ticks_nf:
            gx = rbx0 + (fv / max_nf) * rbw_max
            s.append(f'<line x1="{gx:.1f}" y1="{ry0-4}" x2="{gx:.1f}" y2="{ry0 + 15*rrh}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{gx:.1f}" y="{ry0 + 15*rrh + 18}" text-anchor="middle" class="tick">{_fmt_num(fv)}</text>')
        for idx, c in enumerate(top_freq):
            cy = ry0 + idx * rrh
            col = COLORS[c["origin"]]
            name = c["canonical_name"][:25] + "..." if len(c["canonical_name"]) > 27 else c["canonical_name"]
            s.append(f'<text x="{rbx0-10}" y="{cy+17}" text-anchor="end" style="font-size:11px;font-weight:600;fill:#1E293B;">{_esc(name)}</text>')
            w = (c["n_features"] / max_nf) * rbw_max
            s.append(f'<rect x="{rbx0}" y="{cy+4}" width="{w:.1f}" height="19" rx="3" fill="{col}" fill-opacity="0.86"/>')
            s.append(f'<text x="{rbx0 + w + 6:.1f}" y="{cy+17}" style="font-size:10px;font-weight:600;fill:#1E293B;">{c["n_features"]:,} ({c["n_samples"]}s)</text>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig3_top_compounds_bar", "\n".join(s))

    # --- Figure 4: RT vs m/z Landscape ---
    def make_fig4() -> Path:
        W, H = 1220, 620
        s = [_svg_header(W, H)]
        s.append('<text x="36" y="38" class="title">Figure 4. LC-MS2 Chromatographic &amp; Mass Landscape (RT vs. Precursor m/z)</text>')
        s.append(f'<text x="36" y="58" class="subtitle">Unknown MS2 background (grey, sampled from {feat_unknown:,}) overlaid with {len(canon_summary):,} unique canonical compounds</text>')
        px, py, pw, ph = 86, 84, 1088, 452
        s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#FFFFFF" stroke="{COLORS["border"]}" stroke-width="1.2"/>')
        rt_max = max(36.0, max((c["best_rt_min"] for c in canon_summary), default=35.0) * 1.05)
        mz_min, mz_max = 80.0, 720.0
        tx = lambda rt: px + (rt / rt_max) * pw
        ty = lambda mz: py + ph - ((mz - mz_min) / (mz_max - mz_min)) * ph
        for i in range(0, 7):
            rtv = round(rt_max * i / 6.0, 1)
            x = tx(rtv)
            s.append(f'<line x1="{x:.1f}" y1="{py}" x2="{x:.1f}" y2="{py+ph}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{x:.1f}" y="{py+ph+20}" text-anchor="middle" class="tick">{rtv:.0f}</text>')
        for mzv in range(100, 750, 100):
            y = ty(mzv)
            s.append(f'<line x1="{px}" y1="{y:.1f}" x2="{px+pw}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{px-10}" y="{y+4:.1f}" text-anchor="end" class="tick">{mzv}</text>')
        s.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+42}" text-anchor="middle" class="axis-label">Retention Time (min)</text>')
        s.append(f'<text x="28" y="{py+ph/2:.1f}" text-anchor="middle" transform="rotate(-90, 28, {py+ph/2:.1f})" class="axis-label">Precursor m/z</text>')
        s.append("\n".join(f'<circle cx="{tx(rt):.1f}" cy="{ty(mz):.1f}" r="1.6" fill="#CBD5E1" fill-opacity="0.40"/>' for rt, mz in unk_sample if rt <= rt_max))
        draw_order = {"Contaminant / Background": 0, "Ambiguous / Artifact": 1, "Plant Primary Metabolite": 2, "Plant Secondary Metabolite": 3}
        for c in sorted(canon_summary, key=lambda x: draw_order.get(x["origin"], 0)):
            if mz_min <= c["best_mz"] <= mz_max and 0.0 <= c["best_rt_min"] <= rt_max:
                rad = max(3.2, min(9.0, (math.log10(max(1e4, c["max_intensity"])) - 5.0) * 1.8))
                s.append(f'<circle cx="{tx(c["best_rt_min"]):.1f}" cy="{ty(c["best_mz"]):.1f}" r="{rad:.1f}" fill="{COLORS[c["origin"]]}" fill-opacity="0.72" stroke="#FFFFFF" stroke-width="0.7"/>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig4_rt_mz_feature_map", "\n".join(s))

    # --- Figure 5: Match Quality Diagnostics ---
    def make_fig5() -> Path:
        W, H = 1240, 760
        s = [_svg_header(W, H)]
        s.append('<text x="36" y="38" class="title">Figure 5. Spectral Library Matching Quality &amp; Mass Accuracy Diagnostics</text>')
        s.append(f'<text x="36" y="58" class="subtitle">Modified cosine scores, precursor ppm accuracy, matched peaks, and library attribution (n = {id_tot:,} Rank-1 matches)</text>')
        panels = [(36, 78, 570, 315), (634, 78, 570, 315), (36, 415, 570, 315), (634, 415, 570, 315)]
        for px, py, pw, ph in panels:
            s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')

        # Panel A: Cosine histogram
        px, py, pw, ph = panels[0]
        s.append(f'<text x="{px+18}" y="{py+26}" class="panel-title">A. Modified Cosine Score Distribution</text>')
        ax0, ay0, aw, ah = px + 62, py + 48, 476, 206
        pos_b, neg_b = [0] * 12, [0] * 12
        for r in rank1:
            bi = min(11, max(0, int((r["score_f"] - 0.70) / 0.025)))
            if r["polarity"] == "positive":
                pos_b[bi] += 1
            else:
                neg_b[bi] += 1
        ymax_a, ticks_ya = _nice_ceil(max((p + n for p, n in zip(pos_b, neg_b)), default=1), 5)
        for yv in ticks_ya:
            y = ay0 + ah - (yv / ymax_a) * ah
            s.append(f'<line x1="{ax0}" y1="{y:.1f}" x2="{ax0+aw}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{ax0-8}" y="{y+4:.1f}" text-anchor="end" class="tick">{_fmt_num(yv)}</text>')
        bw = aw / 12.0
        for i in range(12):
            x = ax0 + i * bw + 3
            hp, hn = (pos_b[i] / ymax_a) * ah, (neg_b[i] / ymax_a) * ah
            s.append(f'<rect x="{x:.1f}" y="{ay0+ah-hp:.1f}" width="{bw-6:.1f}" height="{hp:.1f}" fill="{COLORS["positive"]}" fill-opacity="0.85"/>')
            s.append(f'<rect x="{x:.1f}" y="{ay0+ah-hp-hn:.1f}" width="{bw-6:.1f}" height="{hn:.1f}" fill="{COLORS["negative"]}" fill-opacity="0.85"/>')
        if rank1:
            mx = ax0 + ((med_cosine - 0.70) / 0.30) * aw
            s.append(f'<line x1="{mx:.1f}" y1="{ay0}" x2="{mx:.1f}" y2="{ay0+ah}" stroke="#0F172A" stroke-dasharray="4,3" stroke-width="1.5"/>')
            s.append(f'<text x="{mx-6:.1f}" y="{ay0+14}" text-anchor="end" style="font-size:10.5px;font-weight:700;fill:#0F172A;">Median = {med_cosine:.3f}</text>')
        for sv in [0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
            s.append(f'<text x="{ax0 + ((sv-0.70)/0.30)*aw:.1f}" y="{ay0+ah+16}" text-anchor="middle" class="tick">{sv:.2f}</text>')

        # Panel B: PPM vs Cosine
        px, py, pw, ph = panels[1]
        s.append(f'<text x="{px+18}" y="{py+26}" class="panel-title">B. Precursor Mass Accuracy (ppm vs. Cosine)</text>')
        bx0, by0, bw2, bh2 = px + 58, py + 48, 480, 206
        ppm_lo, ppm_hi = -15.0, 15.0
        btx = lambda sc: bx0 + ((sc - 0.69) / 0.32) * bw2
        bty = lambda ppm: by0 + bh2 - ((ppm - ppm_lo) / (ppm_hi - ppm_lo)) * bh2
        s.append(f'<rect x="{bx0}" y="{bty(5):.1f}" width="{bw2}" height="{bty(-5)-bty(5):.1f}" fill="#ECFDF5" fill-opacity="0.7"/>')
        for pv in [-15, -10, -5, 0, 5, 10, 15]:
            y = bty(pv)
            s.append(f'<line x1="{bx0}" y1="{y:.1f}" x2="{bx0+bw2}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="0.8"/>')
            s.append(f'<text x="{bx0-8}" y="{y+4:.1f}" text-anchor="end" class="tick">{pv:+d}</text>')
        sample_b = rank1 if len(rank1) <= 2500 else rng.sample(rank1, 2500)
        for r in sample_b:
            ppm_c = max(ppm_lo + 0.3, min(ppm_hi - 0.3, r["ppm_f"]))
            s.append(f'<circle cx="{btx(r["score_f"]):.1f}" cy="{bty(ppm_c):.1f}" r="2.6" fill="{COLORS[r["origin"]]}" fill-opacity="0.55"/>')
        s.append(f'<text x="{bx0+8}" y="{bty(-12.8):.1f}" style="font-size:10px;font-weight:700;fill:#047857;">Median |error| = {med_abs_ppm:.2f} ppm ({pct_within_5ppm:.1f}% within +/-5 ppm)</text>')

        # Panel C: Matched peaks
        px, py, pw, ph = panels[2]
        s.append(f'<text x="{px+18}" y="{py+26}" class="panel-title">C. Matched MS2 Fragment Peaks</text>')
        cx0, cy0, cw, ch = px + 62, py + 48, 476, 206
        pk_bins = [("4", lambda p: p == 4), ("5", lambda p: p == 5), ("6", lambda p: p == 6), ("7", lambda p: p == 7),
                   ("8-9", lambda p: 8 <= p <= 9), ("10-14", lambda p: 10 <= p <= 14), ("15-24", lambda p: 15 <= p <= 24), ("25+", lambda p: p >= 25)]
        pk_bio = [sum(1 for r in rank1 if fn(r["peaks_i"]) and r["origin"].startswith("Plant")) for _, fn in pk_bins]
        pk_oth = [sum(1 for r in rank1 if fn(r["peaks_i"]) and not r["origin"].startswith("Plant")) for _, fn in pk_bins]
        ymax_c, ticks_yc = _nice_ceil(max((b + o for b, o in zip(pk_bio, pk_oth)), default=1), 5)
        for yv in ticks_yc:
            y = cy0 + ch - (yv / ymax_c) * ch
            s.append(f'<line x1="{cx0}" y1="{y:.1f}" x2="{cx0+cw}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{cx0-8}" y="{y+4:.1f}" text-anchor="end" class="tick">{_fmt_num(yv)}</text>')
        bw_c = cw / len(pk_bins)
        for i, (lbl, _) in enumerate(pk_bins):
            x = cx0 + i * bw_c + 8
            wb = bw_c - 16
            hb, ho = (pk_bio[i] / ymax_c) * ch, (pk_oth[i] / ymax_c) * ch
            s.append(f'<rect x="{x:.1f}" y="{cy0+ch-hb:.1f}" width="{wb:.1f}" height="{hb:.1f}" fill="{COLORS["Plant Secondary Metabolite"]}" fill-opacity="0.88"/>')
            s.append(f'<rect x="{x:.1f}" y="{cy0+ch-hb-ho:.1f}" width="{wb:.1f}" height="{ho:.1f}" fill="#94A3B8" fill-opacity="0.75"/>')
            s.append(f'<text x="{x+wb/2:.1f}" y="{cy0+ch+16}" text-anchor="middle" class="tick">{lbl}</text>')

        # Panel D: Library sources
        px, py, pw, ph = panels[3]
        s.append(f'<text x="{px+18}" y="{py+26}" class="panel-title">D. Top Reference Library Contributors</text>')
        lib_cnt = collections.Counter(r["lib_src"] for r in rank1)
        top_libs = lib_cnt.most_common(10)
        dx0, dw = px + 188, 280
        dy0, drh = py + 44, 21.5
        max_lv, ticks_lv = _nice_ceil(max((v for _, v in top_libs), default=1), 4)
        for idx, (lname, cnt) in enumerate(top_libs):
            cy = dy0 + idx * drh
            col = "#7C3AED" if "GNPS" in lname else "#0284C7"
            s.append(f'<text x="{dx0-8}" y="{cy+14}" text-anchor="end" style="font-size:10.5px;font-weight:600;fill:#1E293B;">{_esc(lname[:26])}</text>')
            w = (cnt / max_lv) * dw
            s.append(f'<rect x="{dx0}" y="{cy+3}" width="{w:.1f}" height="14" rx="2.5" fill="{col}" fill-opacity="0.86"/>')
            s.append(f'<text x="{dx0+w+5:.1f}" y="{cy+14}" style="font-size:9.5px;font-weight:600;fill:#1E293B;">{cnt:,}</text>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig5_match_quality_diagnostics", "\n".join(s))

    # --- Figure 6: RT Elution Profile ---
    def make_fig6() -> Path:
        W, H = 1220, 560
        s = [_svg_header(W, H)]
        s.append('<text x="36" y="38" class="title">Figure 6. Chromatographic Elution Profile Across the LC Gradient</text>')
        s.append(f'<text x="36" y="58" class="subtitle">2.5-minute retention time bins across {feat_total:,} cleaned MS2 features and {id_tot:,} Rank-1 matches</text>')
        origins = ["Plant Secondary Metabolite", "Plant Primary Metabolite", "Ambiguous / Artifact", "Contaminant / Background"]
        bin_orig = [{o: 0 for o in origins} for _ in range(N_RT_BINS)]
        for r in rank1:
            bi = min(N_RT_BINS - 1, max(0, int(r["rt_min"] / BIN_W_MIN)))
            bin_orig[bi][r["origin"]] += 1

        px, py, pw, ph = 86, 86, 1084, 240
        s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{px+14}" y="{py+22}" class="panel-title">A. Identified Features by Retention Time Window</text>')
        ymax_top, ticks_top = _nice_ceil(max((sum(b.values()) for b in bin_orig), default=1) * 1.15, 4)
        ay_top, ah_top = py + 34, ph - 44
        for yv in ticks_top:
            y = ay_top + ah_top - (yv / ymax_top) * ah_top
            s.append(f'<line x1="{px}" y1="{y:.1f}" x2="{px+pw}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{px-10}" y="{y+4:.1f}" text-anchor="end" class="tick">{_fmt_num(yv)}</text>')
        bw = pw / N_RT_BINS
        for i in range(N_RT_BINS):
            x, w, cur_y = px + i * bw + 8, bw - 16, ay_top + ah_top
            for o in origins:
                h = (bin_orig[i][o] / ymax_top) * ah_top
                if h > 0:
                    s.append(f'<rect x="{x:.1f}" y="{cur_y-h:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{COLORS[o]}" stroke="#FFFFFF" stroke-width="0.6"/>')
                    cur_y -= h

        py2, ph2 = 342, 148
        s.append(f'<rect x="{px}" y="{py2}" width="{pw}" height="{ph2}" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{px+14}" y="{py2+20}" class="panel-title">B. Total Cleaned MS2 Feature Density ({feat_total:,} Features)</text>')
        ay2, ah2 = py2 + 30, ph2 - 38
        ymax_bot, ticks_bot = _nice_ceil(max(bin_total_ms2, default=1) * 1.1, 2)
        for yv in ticks_bot:
            y = ay2 + ah2 - (yv / ymax_bot) * ah2
            s.append(f'<line x1="{px}" y1="{y:.1f}" x2="{px+pw}" y2="{y:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
            s.append(f'<text x="{px-10}" y="{y+4:.1f}" text-anchor="end" class="tick">{_fmt_num(yv)}</text>')
        for i in range(N_RT_BINS):
            x, w = px + i * bw + 8, bw - 16
            h_tot = (bin_total_ms2[i] / ymax_bot) * ah2
            h_id = (sum(bin_orig[i].values()) / ymax_bot) * ah2
            s.append(f'<rect x="{x:.1f}" y="{ay2+ah2-h_tot:.1f}" width="{w:.1f}" height="{h_tot:.1f}" fill="#CBD5E1"/>')
            s.append(f'<rect x="{x:.1f}" y="{ay2+ah2-h_id:.1f}" width="{w:.1f}" height="{h_id:.1f}" fill="#2563EB"/>')
            s.append(f'<text x="{x+w/2:.1f}" y="{py2+ph2+17}" text-anchor="middle" class="tick">{i*2.5:.0f}-{(i+1)*2.5:.0f}</text>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig6_rt_chromatogram_profile", "\n".join(s))

    # --- Figure 7: Sample Cohort Overview ---
    def make_fig7() -> Path:
        W, H = 1220, 520
        s = [_svg_header(W, H)]
        pct_cov = (n_analyzed / max(1, n_manifest)) * 100.0
        s.append(f'<text x="36" y="38" class="title">Figure 7. Sample Cohort Inventory (n = {n_manifest} Samples)</text>')
        s.append(f'<text x="36" y="58" class="subtitle">Processed: {n_analyzed}/{n_manifest} ({pct_cov:.1f}%) | Blanks: {n_blanks}</text>')

        lx, ly, lw, lh = 36, 78, 690, 412
        s.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        fam_cnt = collections.Counter(r.get("family", "") for r in manifest if r.get("family"))
        if fam_cnt:
            s.append(f'<text x="{lx+18}" y="{ly+28}" class="panel-title">A. Samples by Plant Family ({len(fam_cnt)} Families)</text>')
            items = [(k.split(" ")[0], v) for k, v in fam_cnt.most_common(14)]
        else:
            s.append(f'<text x="{lx+18}" y="{ly+28}" class="panel-title">A. Samples by Format / Vendor</text>')
            v_cnt = collections.Counter(r.get("vendor", "mzml") for r in manifest) or collections.Counter({"mzml": n_analyzed})
            items = v_cnt.most_common(10)

        bx0, bw_max = lx + 160, 445
        y0, rh = ly + 46, 23.5
        max_fc, ticks_fc = _nice_ceil(max((v for _, v in items), default=1), 5)
        for idx, (label, cnt) in enumerate(items):
            cy = y0 + idx * rh
            s.append(f'<text x="{bx0-10}" y="{cy+14}" text-anchor="end" style="font-size:11px;font-weight:600;fill:#1E293B;">{_esc(label[:22])}</text>')
            w = (cnt / max_fc) * bw_max
            s.append(f'<rect x="{bx0}" y="{cy+2.5}" width="{w:.1f}" height="16" rx="3" fill="#0F766E" fill-opacity="0.88"/>')
            s.append(f'<text x="{bx0+w+6:.1f}" y="{cy+14}" style="font-size:10.5px;font-weight:600;fill:#1E293B;">{cnt}</text>')

        rx, ry, rw, rh_box = 750, 78, 434, 412
        s.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh_box}" rx="10" fill="{COLORS["panel_bg"]}" stroke="{COLORS["border"]}" stroke-width="1"/>')
        s.append(f'<text x="{rx+18}" y="{ry+28}" class="panel-title">B. Pipeline Processing Coverage</text>')
        bar_w = max(6.0, (n_analyzed / max(1, n_manifest)) * (rw - 68))
        s.append(f'<text x="{rx+24}" y="{ry+78}" style="font-size:13px;fill:#334155;">Analyzed Samples: <tspan font-weight="700" fill="#0F766E">{n_analyzed} / {n_manifest} ({pct_cov:.1f}%)</tspan></text>')
        s.append(f'<text x="{rx+24}" y="{ry+104}" style="font-size:13px;fill:#334155;">Solvent Blanks: <tspan font-weight="700" fill="{"#16A34A" if n_blanks else "#E11D48"}">{n_blanks}</tspan></text>')
        s.append(f'<text x="{rx+24}" y="{ry+130}" style="font-size:13px;fill:#334155;">Unique Compounds: <tspan font-weight="700" fill="#2563EB">{len(canon_summary):,}</tspan></text>')
        s.append(f'<rect x="{rx+24}" y="{ry+158}" width="{rw-48}" height="14" rx="7" fill="#E2E8F0"/>')
        s.append(f'<rect x="{rx+24}" y="{ry+158}" width="{bar_w:.1f}" height="14" rx="7" fill="#0F766E"/>')
        s.append("</svg>")
        return _save_fig(fig_dir, "fig7_dataset_manifest_overview", "\n".join(s))

    fig1 = make_fig1()
    fig2 = make_fig2()
    fig3 = make_fig3()
    fig4 = make_fig4()
    fig5 = make_fig5()
    fig6 = make_fig6()
    fig7 = make_fig7()

    # Representative mirror plots (PNG or SVG)
    mirror_cards_html = []
    mirror_dir = results_dir / "mirror_plots"
    if mirror_dir.is_dir():
        plots = sorted(mirror_dir.glob("*.png")) or sorted(mirror_dir.glob("*.svg"))
        seen_keys = set()
        picked = []
        for mp in plots:
            parts = mp.stem.split("_", 4)
            key = parts[-1].lower() if parts else mp.stem.lower()
            if key in seen_keys and len(plots) > 12:
                continue
            seen_keys.add(key)
            picked.append(mp)
            if len(picked) >= 6:
                break
        for mp in picked:
            uri = _img_to_data_uri(mp)
            label = mp.stem.replace("_", " ")
            mirror_cards_html.append(
                f'<div class="mirror-card"><img src="{uri}" alt="{_esc(label)}" />'
                f'<div class="cap"><strong>{_esc(label)}</strong></div></div>'
            )

    table_json = json.dumps(
        sorted(canon_summary, key=lambda x: (0 if x["origin"].startswith("Plant") else 1, -x["n_samples"], -x["best_cosine"]))
    )

    n_sec_comp = comp_counts["Plant Secondary Metabolite"]
    n_pri_comp = comp_counts["Plant Primary Metabolite"]
    n_con_comp = comp_counts["Contaminant / Background"]
    n_amb_comp = comp_counts["Ambiguous / Artifact"]
    n_plant_comp = n_sec_comp + n_pri_comp
    n_con_feat = feat_counts["Contaminant / Background"]
    pct_con_feat = (n_con_feat / max(1, id_tot)) * 100.0
    pct_id_tot = (id_tot / max(1, feat_total)) * 100.0
    pct_id_pos = (id_pos / max(1, feat_pos)) * 100.0
    pct_id_neg = (id_neg / max(1, feat_neg)) * 100.0

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>MS/MS Identification Report — {_esc(cohort_title)}</title>
<style>
  :root {{
    --bg: #F8FAFC; --card: #FFFFFF; --text: #0F172A; --muted: #475569; --border: #E2E8F0;
    --teal: #0F766E; --green: #16A34A; --rose: #E11D48; --amber: #D97706; --blue: #2563EB;
  }}
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: var(--bg); color: var(--text); line-height: 1.55; }}
  header {{ background: linear-gradient(135deg, #0F172A 0%, #134E4A 100%); color: #fff; padding: 34px 28px 28px; }}
  .container {{ max-width: 1260px; margin: 0 auto; padding: 0 24px; }}
  header h1 {{ margin: 0 0 8px; font-size: 26px; font-weight: 700; }}
  header p {{ margin: 0; color: #CCFBF1; font-size: 14.5px; }}
  main {{ padding: 26px 0 56px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(195px, 1fr)); gap: 14px; margin-bottom: 24px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: 12px; padding: 16px 18px; }}
  .kpi .label {{ font-size: 11.5px; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); font-weight: 600; }}
  .kpi .value {{ font-size: 26px; font-weight: 800; margin: 4px 0 2px; }}
  .kpi .sub {{ font-size: 12px; color: var(--muted); }}
  .kpi.teal .value {{ color: var(--teal); }} .kpi.rose .value {{ color: var(--rose); }} .kpi.blue .value {{ color: var(--blue); }}
  section {{ background: var(--card); border: 1px solid var(--border); border-radius: 14px; padding: 22px 24px; margin-bottom: 22px; }}
  h2 {{ margin: 0 0 12px; font-size: 18.5px; border-bottom: 2px solid #F1F5F9; padding-bottom: 8px; }}
  .fig-wrap {{ margin: 14px 0; text-align: center; }}
  .fig-wrap img {{ max-width: 100%; height: auto; border: 1px solid var(--border); border-radius: 8px; }}
  .mirror-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 14px; }}
  .mirror-card {{ border: 1px solid var(--border); border-radius: 10px; padding: 12px; background: #F8FAFC; }}
  .mirror-card img {{ width: 100%; height: auto; border-radius: 6px; background: #fff; }}
  .mirror-card .cap {{ font-size: 12px; color: var(--muted); margin-top: 8px; word-break: break-word; }}
  .controls {{ display: flex; flex-wrap: wrap; gap: 10px; margin-bottom: 12px; align-items: center; }}
  .controls input, .controls select {{ padding: 8px 12px; border: 1px solid var(--border); border-radius: 8px; font-size: 13.5px; }}
  .controls input {{ flex: 1; min-width: 220px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid var(--border); }}
  th {{ background: #F8FAFC; font-weight: 700; position: sticky; top: 0; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 700; color: #fff; }}
  .b-sec {{ background: var(--teal); }} .b-pri {{ background: var(--green); }} .b-con {{ background: var(--rose); }} .b-amb {{ background: var(--amber); }}
  .table-scroll {{ max-height: 520px; overflow-y: auto; border: 1px solid var(--border); border-radius: 8px; }}
  footer {{ text-align: center; color: var(--muted); font-size: 12px; padding: 20px; }}
</style>
</head>
<body>
<header>
  <div class="container">
    <h1>LC-MS/MS Metabolite Identification Report</h1>
    <p>{_esc(cohort_title)}</p>
  </div>
</header>
<main class="container">
  <div class="kpi-grid">
    <div class="kpi blue"><div class="label">Cleaned MS2 Features</div><div class="value">{feat_total:,}</div><div class="sub">{feat_pos:,} ESI+ &bull; {feat_neg:,} ESI&minus;</div></div>
    <div class="kpi"><div class="label">Rank-1 Matches</div><div class="value">{id_tot:,}</div><div class="sub">{pct_id_tot:.2f}% (ESI+ {pct_id_pos:.1f}%, ESI&minus; {pct_id_neg:.1f}%)</div></div>
    <div class="kpi teal"><div class="label">Metabolites</div><div class="value">{n_plant_comp:,}</div><div class="sub">{n_sec_comp:,} secondary &bull; {n_pri_comp:,} primary ({n_dual_pol_plant:,} dual-pol)</div></div>
    <div class="kpi rose"><div class="label">Background / Bleed</div><div class="value">{pct_con_feat:.1f}%</div><div class="sub">{n_con_feat:,} features ({n_con_comp:,} compounds)</div></div>
    <div class="kpi"><div class="label">Median Cosine</div><div class="value">{med_cosine:.3f}</div><div class="sub">Median |error| {med_abs_ppm:.2f} ppm</div></div>
    <div class="kpi"><div class="label">Samples Analyzed</div><div class="value">{n_analyzed} / {n_manifest}</div><div class="sub">Blanks: {n_blanks}</div></div>
  </div>
  <section><h2>1. Overview &amp; Origin Breakdown</h2><div class="fig-wrap"><img src="{_img_to_data_uri(fig1)}" alt="Figure 1" /></div></section>
  <section><h2>2. Chemical Classes &amp; Top Identifications</h2><div class="fig-wrap"><img src="{_img_to_data_uri(fig2)}" alt="Figure 2" /></div><div class="fig-wrap"><img src="{_img_to_data_uri(fig3)}" alt="Figure 3" /></div></section>
  <section><h2>3. Chromatographic &amp; Mass Landscape</h2><div class="fig-wrap"><img src="{_img_to_data_uri(fig4)}" alt="Figure 4" /></div><div class="fig-wrap"><img src="{_img_to_data_uri(fig6)}" alt="Figure 6" /></div></section>
  <section><h2>4. Match Quality &amp; Library Diagnostics</h2><div class="fig-wrap"><img src="{_img_to_data_uri(fig5)}" alt="Figure 5" /></div></section>
  <section><h2>5. Representative MS/MS Mirror Plots</h2><div class="mirror-grid">{"".join(mirror_cards_html) if mirror_cards_html else "<p>No mirror plots generated.</p>"}</div></section>
  <section>
    <h2>6. Interactive Curated Compound Explorer ({len(canon_summary):,} Canonical Compounds)</h2>
    <div class="controls">
      <input id="searchBox" type="text" placeholder="Search compound, class, formula, library ID..." />
      <select id="originFilter">
        <option value="ALL">All Origins ({len(canon_summary):,})</option>
        <option value="Plant Secondary Metabolite">Plant Secondary ({n_sec_comp:,})</option>
        <option value="Plant Primary Metabolite">Plant Primary ({n_pri_comp:,})</option>
        <option value="Contaminant / Background">Contaminant ({n_con_comp:,})</option>
        <option value="Ambiguous / Artifact">Ambiguous ({n_amb_comp:,})</option>
      </select>
      <span id="rowCount" style="font-size:13px;color:#475569;font-weight:600;"></span>
    </div>
    <div class="table-scroll">
      <table id="compTable">
        <thead><tr><th>Compound</th><th>Origin</th><th>Class</th><th>Pol</th><th>Samples</th><th>Features</th><th>Cosine</th><th>Peaks</th><th>m/z</th><th>ppm</th><th>RT (min)</th><th>Formula</th></tr></thead>
        <tbody></tbody>
      </table>
    </div>
  </section>
  <section><h2>7. Sample Cohort Overview</h2><div class="fig-wrap"><img src="{_img_to_data_uri(fig7)}" alt="Figure 7" /></div></section>
</main>
<footer>Plant MS/MS Metabolomics App &bull; Created by Shih-Yi Winnie Hsiung &bull; Origin of testing data: Taipei Medical University, Taiwan &bull; Putative MSI Level 2 annotations</footer>
<script>
const DATA = {table_json};
const badgeMap = {{"Plant Secondary Metabolite":["b-sec","Plant Secondary"],"Plant Primary Metabolite":["b-pri","Plant Primary"],"Contaminant / Background":["b-con","Contaminant"],"Ambiguous / Artifact":["b-amb","Ambiguous"]}};
function escH(s){{return String(s??"").replace(/[&<>"']/g,c=>({{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}}[c]));}}
function render(){{
  const q=document.getElementById("searchBox").value.trim().toLowerCase();
  const orig=document.getElementById("originFilter").value;
  const rows=DATA.filter(d=>(orig==="ALL"||d.origin===orig)&&(!q||(d.canonical_name+" "+d.chem_class+" "+d.formula+" "+d.best_library_id).toLowerCase().includes(q)));
  document.getElementById("rowCount").textContent=`Showing ${{rows.length}} of ${{DATA.length}} compounds`;
  document.querySelector("#compTable tbody").innerHTML=rows.slice(0,500).map(d=>{{
    const [bcls,blbl]=badgeMap[d.origin]||["b-amb",d.origin];
    const rtTxt=d.n_features>1?`${{d.rt_min_lo.toFixed(1)}}–${{d.rt_min_hi.toFixed(1)}}`:d.best_rt_min.toFixed(2);
    return `<tr><td><strong>${{escH(d.canonical_name)}}</strong></td><td><span class="badge ${{bcls}}">${{blbl}}</span></td><td>${{escH(d.chem_class)}}</td><td><code>${{d.polarities}}</code></td><td>${{d.n_samples}}</td><td>${{d.n_features.toLocaleString()}}</td><td><strong>${{d.best_cosine.toFixed(4)}}</strong></td><td>${{d.best_peaks}}</td><td>${{d.best_mz.toFixed(4)}}</td><td>${{d.best_ppm>=0?"+":""}}${{d.best_ppm.toFixed(2)}}</td><td>${{rtTxt}}</td><td><code>${{escH(d.formula||"—")}}</code></td></tr>`;
  }}).join("");
}}
document.getElementById("searchBox").addEventListener("input",render);
document.getElementById("originFilter").addEventListener("change",render);
render();
</script>
</body>
</html>
"""
    out_html = report_dir / "identification_report.html"
    out_html.write_text(html_doc, encoding="utf-8")
    return out_html


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Generate standalone interactive HTML report & figures from MS/MS results.")
    parser.add_argument("--results", default="results", help="Path to results directory (default: results)")
    parser.add_argument("--out", default=None, help="Output report directory (default: <results>/report)")
    args = parser.parse_args(argv)
    out_html = generate_report(Path(args.results), Path(args.out) if args.out else None)
    print(f"Generated interactive HTML report: {out_html}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
