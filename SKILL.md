---
name: evosub
description: Load this skill when the user wants to mine MS/MS fragmentation
  patterns for a known substructure from tandem mass spectrometry data (MGF files)
  using EvoSub. Handles running the evolutionary algorithm and interpreting results.
---

# EvoSub
EvoSub finds fragmentation patterns (motifs) characteristic of a substructure
(SMILES/SMARTS) in an MGF peak list.

## Setup
git clone https://github.com/j-a-dietrich/EvoSub && cd EvoSub
pip install -r requirements.txt

## Usage
Run headless, never launch the Streamlit UI unless asked:

from evosub_fast import run_evolution
best_motif_specs, best_motifs, _, _, final_fitness = run_evolution(
    filename, smiles_list, input_type, n_generations=500, n_motifs=100, ...)

## Parameter guidance
- input_type: "SMARTS" or "SMILES"
- tp_base / fp_penalty: tune precision vs recall ...
(max_weight/min_weight filter fragment m/z, etc.)
