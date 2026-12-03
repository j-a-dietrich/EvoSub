# 🧬 EvoSub — Spectral Annotation Engine

A Streamlit app for annotating mass spectra with structural queries, styled after MassBank 3.

## Features

- **Draw molecules** using the embedded JSME editor (same library as MassBank 3)
- **Paste a SMILES** string directly
- **Upload a list of SMILES** (one per line)
- **Upload MGF or MSP** spectral files
- **Configure** mass tolerance, cosine threshold, ionization mode, fragmentation method
- **One-click annotation** with the EVOLVE button
- Evolution-themed quotes because science should be fun 🦕

## Setup

```bash
pip install streamlit
streamlit run app.py
```

App will open at http://localhost:8501

## Architecture

```
app.py
 ├── Sidebar
 │    ├── JSME molecule editor (embedded via HTML component)
 │    ├── Single SMILES input tab
 │    ├── Bulk SMILES list tab
 │    ├── MGF/MSP file uploader
 │    └── EVOLVE & ANNOTATE button
 └── Main panel
      ├── Results tab (annotation hits with cosine scores)
      ├── Input Preview tab (loaded structures + file preview)
      └── Settings tab (ppm tolerance, cosine threshold, etc.)
```

## Backend integration

In production, replace the mock result loop in the Results tab with calls to:
- `parse_mgf()` / `parse_msp()` for spectral file parsing
- `rdkit` / `matchms` for SMILES → fragment enumeration
- `matchms.similarity.CosineGreedy` for scoring
- Your preferred annotation database (MassBank, GNPS, etc.)
