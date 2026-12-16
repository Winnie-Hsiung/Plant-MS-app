# Plant MS/MS Metabolomics App

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25276136.svg)](https://doi.org/10.5281/zenodo.25276136)

A **100% local, privacy-first desktop web app & CLI pipeline** for LC-MS/MS metabolomics annotation. Researchers can clone or download this app and analyze their own **Thermo `.raw`**, **Waters `.raw/`**, or **`.mzML`** files completely on their own machine — no data is ever uploaded to any cloud server.

---

## Screenshots

### Local Web Interface & Interactive MS2 Mirror Plots
![Plant MS/MS Metabolomics App User Interface](docs/ui-user-interface.png)

### Built-In Scope & Sample Limitations Guide
![Scope and Sample Limitations](docs/ui-sample-limitations.png)

---

## Key Features

- **User-Only / 100% Local**: Binds strictly to `127.0.0.1` (loopback). All `.raw`, `.mzML`, spectral libraries, and results stay on your computer.
- **Zero-Dependency Quick Start**: Runs out-of-the-box with Python 3.9+ standard library only. Installing `requirements.txt` optionally upgrades scoring to [`matchms`](https://github.com/matchms/matchms) and adds high-DPI PNG mirror plots via `matplotlib`.
- **Multi-Vendor Support**:
  - **Thermo Fisher Orbitrap / Q Exactive (`.raw` single files)**: Auto-detected via binary header, including **polarity-switching ESI+/ESI−** dd-MS² acquisitions.
  - **Waters Q-TOF (`.raw/` directories)**: Scans `.raw/` folders cleanly without descending inside, automatically strips **Leucine Enkephalin LockMass** scans (*m/z* `556.2771` in ESI+ / `554.2615` in ESI−), and flags MS$^E$ / HDMS$^E$ runs that require deconvolution.
  - **Pre-converted `.mzML` files**: Drag-and-drop or browse directly — no vendor converter required.
- **Both `.mgf` & `.msp` Reference Libraries**: Drop any GNPS2 `.mgf` and/or MassBank/MoNA `.msp` files into `libraries/` — all files are auto-loaded and polarity-matched (`ESI+` vs `ESI+`, `ESI−` vs `ESI−`).
- **Solvent Blank Subtraction & Feature Deduplication**: Strips background plasticizers/solvent peaks using optional blank runs in `data/blanks/` and collapses repeated dd-MS² triggers of the same precursor.
- **Interactive Browser UI**:
  - Native OS folder picker (`Browse`) + drag-and-drop file upload
  - Live progress logs & KPI summary cards
  - Searchable, filterable compound identifications table
  - **Interactive head-to-tail MS2 mirror plots** right inside the app
  - **Auto-generated standalone HTML Report & 7 Publication Figures**: Streams large cohorts safely, auto-classifies compounds into chemical classes & biological vs. contaminant origin, and exports `results/report/identification_report.html` + curated CSVs
  - One-click export of `identifications.csv`, `all_ms2_features.csv`, `sample_manifest.csv`, and `unknowns.mgf` (ready for SIRIUS / GNPS / MetFrag)

---

## Quick Start

### 1. Download / Clone

```bash
git clone https://github.com/Winnie-Hsiung/Plant-MS-app.git
cd Plant-MS-app
```

*(Or click **Code → Download ZIP** on GitHub and unzip it.)*

### 2. (Optional, Recommended) Install Scientific Packages

The app works immediately with Python 3.9+, or install optional `matchms` + `matplotlib`:

```bash
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### 3. Download a Public Spectral Library (Once)

Place **one or more** `.mgf` or `.msp` files inside the `libraries/` folder (no renaming required):
- **GNPS2 (`.mgf`)**: https://library.gnps2.org → e.g. `GNPS-LIBRARY.mgf`, `GNPS-NIH-NATURALPRODUCTSLIBRARY.mgf`, or `ALL_GNPS.mgf`
- **MassBank (`.msp`)**: https://github.com/MassBank/MassBank-data/releases → e.g. `MassBank_NISTformat.msp` or `MassBank_RIKEN.msp`

### 4. Launch the Local App

- **macOS**: Double-click `launch_mac.command` (or run `python3 app.py`)
- **Windows**: Double-click `launch_windows.bat` (or run `python app.py`)
- **Linux**: Run `python3 app.py`

Your browser will open automatically at `http://127.0.0.1:8765`.

---

## Converting Vendor `.raw` Files

If your data is already in **`.mzML`** format, no converter is needed (check *"Skip .raw conversion"* in the app).

If you are starting from vendor **`.raw`** files:
- **Windows**: Install [ProteoWizard (`msconvert`)](https://proteowizard.sourceforge.io/) or [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser) and ensure it is on `PATH`.
- **macOS / Linux**: Install and start **Docker Desktop** — the app automatically converts:
  - Thermo `.raw` files via `quay.io/biocontainers/thermorawfileparser`
  - Waters `.raw/` directories via `chambm/pwiz-skyline-i-agree-to-the-vendor-licenses`

---

## Command-Line Usage (Headless / Batch Mode)

For batch processing or HPC servers, you can also run the pipeline directly from the terminal:

```bash
# Copy default config (optional)
cp config.example.yaml config.yaml

# Run on a custom folder of .raw or .mzML files
python3 -m plant_ms.pipeline --input /path/to/my_samples --libraries libraries --skip-convert

# Run on a subset of samples
python3 -m plant_ms.pipeline --input /path/to/my_samples --sample Curcuma --limit 10
```

---

## Folder Layout

```text
plant-ms-app/
├── app.py                  # Local 127.0.0.1 web app server
├── launch_mac.command      # macOS double-click launcher
├── launch_windows.bat      # Windows double-click launcher
├── config.example.yaml     # Default configuration template
├── requirements.txt        # Optional matchms / matplotlib / pyyaml dependencies
├── plant_ms/
│   ├── pipeline.py         # Core LC-MS/MS engine (Waters + Thermo + .mzML + .mgf/.msp)
│   ├── report.py           # Dynamic 7-figure & standalone interactive HTML report generator
│   └── web/index.html      # Single-page local UI with interactive mirror plots
├── tests/
│   └── test_pipeline.py    # Unit & API tests
├── data/
│   ├── raw/                # Drop sample .raw or .mzML files here (gitignored)
│   ├── blanks/             # Drop optional solvent blanks here (gitignored)
│   └── mzml/               # Auto-generated converted .mzML files (gitignored)
├── libraries/              # Drop GNPS .mgf and/or MassBank .msp here (gitignored)
└── results/                # Auto-generated CSVs, mirror plots, unknowns.mgf (gitignored)
```

---

## Running Tests

```bash
python3 -m unittest discover -s tests -v
```

---

## Scope, Supported Samples & Limitations

This app is designed for **small-molecule, non-protein LC-ESI-MS/MS (DDA) metabolomics** using singly charged ESI+ / ESI− spectra (default fragment range *m/z* 50–1500, configurable via `preprocessing.min_fragment_mz` / `max_fragment_mz` in `config.example.yaml`, e.g., up to *m/z* 2000 for larger singly charged natural products).

### Supported Sample & Compound Types
As long as an appropriate `.mgf` or `.msp` reference library (e.g., GNPS2 or MassBank) is placed in `libraries/`, this app works across:
- **Plant extracts & natural products**: flavonoids, alkaloids, terpenoids, phenolics, saponins, organic acids, lipids, and free amino acids.
- **Microbial & fungal extracts**: secondary metabolites, polyketides, and small singly charged natural products (including small cyclic natural-product peptides cataloged in GNPS/MassBank).
- **Food, herbal / TCM, & beverage extracts**: phytochemicals, polyphenols, and non-volatile flavor/aroma compounds.
- **Small-molecule biofluid & environmental samples**: endogenous small-molecule metabolites, drugs/pharmaceuticals, pesticides, and plasticizers.

### Limitations & Out of Scope

| Area | Limitation | Recommended Alternative / Workaround |
| :--- | :--- | :--- |
| **Non-Protein Only (No Proteomics)** | Built for small-molecule spectral library matching, **not for bottom-up/top-down proteomics, multiply charged tryptic peptides, intact proteins, or oligonucleotides** (no FASTA sequence search, proteolytic cleavage modeling, multiply charged deconvolution, or target-decoy FDR). | Use MaxQuant, MSFragger/FragPipe, or Proteome Discoverer for proteomics. |
| **Acquisition Mode (DDA Only)** | Works out of the box for **Data-Dependent Acquisition (DDA)** such as Thermo Full MS / dd-MS² and Waters FastDDA. **Not directly compatible with Waters MS$^E$ / HDMS$^E$, SWATH, or DIA**, where all ions fragment simultaneously without precursor isolation. | Run external chromatographic deconvolution first (e.g., MS-DIAL or RAMClustR) to export deconvoluted MS2 spectra before matching. |
| **Ionization & Platform** | Built for **high-resolution LC-ESI-MS/MS** (Orbitrap, Q-TOF). **Not intended for GC-EI-MS** (electron ionization without precursor selection) or **spatial MALDI-MSI pixel imaging** (`.imzML`). | Use NIST MS Search / AMDIS / MS-DIAL for GC-EI-MS, or Cardinal / SCiLS for MALDI-MSI. |
| **Putative IDs & Isomer Ambiguity (MSI Level 2)** | Spectral cosine matching provides **putative annotations (MSI Level 2)**, not definitive confirmation (Level 1). **Structural isomers, regioisomers, and stereoisomers** (e.g., flavonoid glycoside isomers or phthalate isomers) often share nearly identical MS/MS spectra and cannot be distinguished by MS2 alone. | Confirm key hits with authentic reference standards (matching RT + MS2) or NMR. |
| **Library Coverage** | Identifications are bounded by the compounds present in the `.mgf` / `.msp` libraries placed in `libraries/`. Uncataloged or novel metabolites will not match. | Unmatched features are automatically exported to `results/unknowns.mgf` for *in silico* structure annotation (SIRIUS, MetFrag, or GNPS Molecular Networking). |
| **MS2-Triggered & Semi-Quantitative** | Extracts features from **MS2-triggered scans** rather than full MS1 chromatographic peak-area (EIC) integration across runs. Very low-abundance ions that never triggered dd-MS² are excluded, and precursor intensity is only semi-quantitative. | Use MZmine or XCMS for full MS1 EIC integration and statistical differential abundance analysis. |
| **Vendor `.raw` Support** | Direct `.raw` conversion supports **Thermo `.raw` files** and **Waters `.raw/` directories** (requiring `ThermoRawFileParser`, ProteoWizard `msconvert`, or Docker Desktop on macOS/Linux). Other vendor formats (Agilent `.d`, Bruker `.d`, SCIEX `.wiff`) are not converted automatically. | Convert other vendor formats to centroided `.mzML` first via ProteoWizard `msconvert`, then load the `.mzML` files directly. |

---

## Disclaimer

Automated MS/MS spectral library matches represent **putative annotations (MSI Level 2)** and should be verified with authentic standards or orthogonal analytical evidence before publication or clinical/regulatory use.

## Author & Copyright

- **Creator**: Shih-Yi Winnie Hsiung
- **Contact**: hsiung@soka-u.jp
- **Origin of Testing Data**: Taipei Medical University, Taiwan
- **Copyright**: Copyright &copy; 2026 Shih-Yi Winnie Hsiung. All rights reserved under the MIT License.

## License

MIT License — see [LICENSE](LICENSE).
