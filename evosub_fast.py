import random
from functools import lru_cache

import numpy as np
from rdkit import Chem
from matchms.importing import load_from_mgf, load_from_msp
import matchms.filtering as msfilters
from tqdm import tqdm
from collections import Counter


# ─────────────────────────────────────────────────────────────────────────
# Loading & querying
# ─────────────────────────────────────────────────────────────────────────

def load_and_check_spectra(path_to_dataset):
    """Loads a file and checks whether all required metadata is available."""
    if type(path_to_dataset) == list:
        loaded_specs = path_to_dataset
    elif path_to_dataset.endswith(".msp"):
        loaded_specs = load_from_msp(path_to_dataset)
    elif path_to_dataset.endswith(".mgf"):
        loaded_specs = load_from_mgf(path_to_dataset)
    else:
        print("Invalid filetype!")
        return []

    specs = []
    for spec in loaded_specs:
        if not spec.get("precursor_mz"):
            continue
        spec = msfilters.select_by_relative_intensity(spec, intensity_from=0.01)
        specs.append(spec)
    return specs


@lru_cache(maxsize=None)
def _mol_from_smiles_cached(smiles):
    """RDKit parsing is by far the most expensive part of check_presence.
    The same SMILES string (query structures, and duplicate compounds in a
    spectral library) gets parsed over and over across rounds/spectra, so we
    cache it once here instead of re-parsing every time."""
    if not smiles:
        return None
    return Chem.MolFromSmiles(smiles)


def _compile_query(compounds, input_type):
    """Precompute the query once per `create_fragment_space` call instead of
    re-parsing/re-normalising it inside `check_presence` for *every single
    spectrum*. For SMARTS/SMILES queries this used to mean re-running RDKit's
    SMILES parser len(loaded_specs) * len(compounds) times; for the
    string-based query types it turns each membership test from an O(n) scan
    into an O(1) set lookup.
    """
    if input_type == "smarts":
        return [m for m in (_mol_from_smiles_cached(s) for s in compounds) if m is not None]
    elif input_type in ("compounds", "cas"):
        return {str(s).strip().lower() for s in compounds}
    elif input_type in ("smiles", "inchikey"):
        return {str(s).strip() for s in compounds}
    return compounds


def check_presence(structure_info, spec, input_type="smarts"):
    """`structure_info` is expected to already be compiled via
    `_compile_query` (a list of RDKit Mols for "smarts", or a set of
    normalised strings otherwise)."""
    if input_type == "smarts":
        mol = _mol_from_smiles_cached(spec.get("smiles"))
        if mol is None:
            return False
        return any(mol.HasSubstructMatch(s) for s in structure_info)
    elif input_type == "compounds":
        c = spec.get("compound_name")
        if not c:
            return False
        return c.strip().lower() in structure_info
    elif input_type == "cas":
        c = spec.get("casno")
        if not c:
            return False
        return str(c).strip().lower() in structure_info
    elif input_type == "smiles":
        c = spec.get("smiles")
        if not c:
            return False
        return c.strip() in structure_info
    elif input_type == "inchikey":
        c = spec.get("inchikey")
        if not c:
            return False
        return c.strip() in structure_info
    return False


def get_frags(spec, precision, frag_input=True, loss_input=False, max_weight=250, min_weight=60):
    if not frag_input and not loss_input:
        raise ValueError("You need to select at least fragments or losses")

    frags = []
    if frag_input:
        peaks = np.round(spec.peaks.mz, precision)
        mask = (peaks > min_weight) & (peaks < max_weight)
        frags.extend(f"frag@{p}" for p in peaks[mask])
    if loss_input:
        losses = np.round(spec.losses.mz, precision)
        frags.extend(f"loss@{l}" for l in losses)
    return frags


def create_fragment_space(
    loaded_specs, compounds, max_weight, min_weight,
    frag_input=True, loss_input=False, input_type="smarts",
    matches_only=False, precision=2, count_threshold=1
):
    """
    Returns (matching_specs, specs, fragment_space, smiles, matching_smiles,
    precomputed_peaks, matching_ids).

    `matching_ids` is the ground truth used downstream for true/false
    positive scoring: the set of id(spec) for spectra where
    `check_presence(...)` was True for the *actual query field*
    (input_type). This is deliberately identity-based rather than
    SMILES-based -- if two spectra happen to share a SMILES string (or
    both have an empty/missing SMILES), that must not make one of them
    "count as" the other when scoring. It also means the ground truth is
    always faithful to whatever field you queried on (cas, compound
    name, inchikey, smiles, or smarts), not silently re-derived from
    SMILES identity later in the pipeline.

    `matches_only` is purely a speed knob: it controls whether
    non-matching spectra are kept around at all (e.g. to serve as
    "decoys" for fitness scoring). It does NOT affect what counts as a
    true positive -- that's always `matching_ids`.
    """
    fragment_counter = Counter()
    specs = []
    smiles = []
    matching_specs = []
    matching_smiles = []
    matching_ids = set()
    precomputed_peaks = {}  # spectrum fragments, computed once and reused everywhere below

    compiled_query = _compile_query(compounds, input_type)

    #print("n input spec", len(loaded_specs))

    for spec in tqdm(loaded_specs):
        presence = check_presence(compiled_query, spec, input_type)
        if not presence and matches_only:
            continue  # Skip non-matching spectra if matches_only=True

        # Compute fragments once per spectrum; reused for every generation
        # of the GA and for the final "which spectra does the winning motif
        # capture" pass, instead of recomputing on demand.
        peaks = get_frags(spec, precision, frag_input, loss_input, max_weight, min_weight)
        precomputed_peaks[id(spec)] = peaks

        specs.append(spec)
        smiles.append(spec.get("smiles"))

        if presence:
            fragment_counter.update(peaks)
            matching_specs.append(spec)
            matching_smiles.append(spec.get("smiles"))
            matching_ids.add(id(spec))

    print("N matched: ", len(matching_specs))
    fragment_space = [peak for peak, count in fragment_counter.items() if count > count_threshold]
    return matching_specs, specs, fragment_space, smiles, matching_smiles, precomputed_peaks, matching_ids


# ─────────────────────────────────────────────────────────────────────────
# Vectorised fitness evaluation
#
# The GA used to test, for every (motif, spectrum) pair, whether
# `set(motif).issubset(set(peaks))` — that's an O(n_motifs * n_specs) sweep
# of Python set operations, rebuilt every single generation. Instead we
# build one boolean (spectra x fragment-space) matrix per round, encode each
# motif as a boolean row over that same fragment space, and get every
# subset test for the whole population in one matrix multiply (BLAS-backed,
# so it runs in optimised C rather than the Python interpreter).
#
# True/false positive status for each spectrum is looked up via
# `matching_ids` (identity, tied to the actual check_presence/input_type
# result from create_fragment_space) -- NOT via SMILES equality. This
# matters whenever input_type != "smiles": e.g. with input_type="cas",
# a spectrum's match status must depend on its CAS number, not on
# whether some other spectrum with the same/blank SMILES happened to
# match.
# ─────────────────────────────────────────────────────────────────────────

def _vectorize_specs(specs, matching_ids, precomputed_peaks, fragment_space):
    frag_index = {frag: i for i, frag in enumerate(fragment_space)}
    n_specs = len(specs)
    n_frags = len(fragment_space)
    spec_mat = np.zeros((n_specs, n_frags), dtype=bool)
    for i, spec in enumerate(specs):
        idxs = [frag_index[p] for p in precomputed_peaks[id(spec)] if p in frag_index]
        if idxs:
            spec_mat[i, idxs] = True
    is_match = np.fromiter(
        (id(spec) in matching_ids for spec in specs), dtype=bool, count=n_specs
    )
    return spec_mat, frag_index, is_match


def _motifs_to_matrix(motifs, frag_index, n_frags):
    n_motifs = len(motifs)
    mat = np.zeros((n_motifs, n_frags), dtype=bool)
    lengths = np.empty(n_motifs, dtype=np.int64)
    mass_terms = np.empty(n_motifs, dtype=np.float64)
    for i, motif in enumerate(motifs):
        idxs = [frag_index[f] for f in motif if f in frag_index]
        if idxs:
            mat[i, idxs] = True
        lengths[i] = len(idxs)
        masses = [float(f[5:]) for f in motif if f in frag_index]
        total = sum(masses)
        mass_terms[i] = ((total + 1) / total) if total else 0.0
    return mat, lengths, mass_terms


def fitness_function(
    motifs,
    matching_ids,
    specs,
    precomputed_peaks,
    tp_base=2,
    fp_penalty=1,
    mass_weight=0,
    motif_weight=0.01,
    fragment_space=None,
    _cache=None,
):
    """Vectorised, numerically-identical-in-spirit replacement for the old
    per-(motif, spectrum) Python loop -- except the true/false-positive
    ground truth now comes from `matching_ids` (identity, tied to the
    actual query field) rather than SMILES equality.

    `_cache`, if provided, is a dict used to reuse the (spec_mat, frag_index,
    is_match) matrices across generations within the same round instead of
    rebuilding them from scratch every call — `run_evolution` supplies this.
    """
    if fragment_space is None:
        fragment_space = sorted({f for motif in motifs for f in motif})

    if _cache is not None and "spec_mat" in _cache:
        spec_mat, frag_index, is_match = _cache["spec_mat"], _cache["frag_index"], _cache["is_match"]
    else:
        spec_mat, frag_index, is_match = _vectorize_specs(
            specs, matching_ids, precomputed_peaks, fragment_space
        )
        if _cache is not None:
            _cache["spec_mat"], _cache["frag_index"], _cache["is_match"] = spec_mat, frag_index, is_match

    if not motifs:
        return np.array([])

    n_frags = spec_mat.shape[1]
    motif_mat, motif_lengths, mass_terms = _motifs_to_matrix(motifs, frag_index, n_frags)

    # One matrix multiply gives, for every (spectrum, motif) pair, how many
    # of the motif's fragments that spectrum contains.
    counts = spec_mat.astype(np.int32) @ motif_mat.T.astype(np.int32)
    full_match = counts == motif_lengths[None, :]  # motif is a full subset of that spectrum

    total_matches = full_match.sum(axis=0)
    tp_matches = (full_match & is_match[:, None]).sum(axis=0)
    fp_matches = total_matches - tp_matches

    fitness = (
        tp_matches * tp_base
        + tp_matches * motif_lengths * motif_weight
        #+ tp_matches * mass_terms * mass_weight
        - fp_matches * fp_penalty
    ).astype(np.float64)
    
    fitness += abs(fitness.min()) if len(fitness) else 0.0
    return fitness


# ─────────────────────────────────────────────────────────────────────────
# Genetic operators
# ─────────────────────────────────────────────────────────────────────────

def initialize_random_motifs(fragment_space, n_motifs=10, min_frags=2, max_frags=5):
    motifs = []
    possible_values = list(range(min_frags, max_frags + 1))
    for _ in range(n_motifs):
        n_frags = random.choice(possible_values)
        motif = random.sample(fragment_space, min(n_frags, len(fragment_space)))
        motifs.append(motif)
    return motifs


def get_elites(motifs, fitnesses, num_elites=2):
    fitnesses = np.asarray(fitnesses)
    if len(fitnesses) == 0:
        return []
    num_elites = min(num_elites, len(fitnesses))
    # argsort once instead of sorting the (motif, fitness) pairs with a
    # Python comparator every generation.
    order = np.argsort(fitnesses, kind="stable")[::-1][:num_elites]
    return [motifs[i] for i in order]


def roulette_wheel_selection_batch(fitnesses, n):
    """Draw `n` roulette-wheel picks in one vectorised pass (np.cumsum +
    np.searchsorted) instead of `n` separate O(len(motifs)) linear scans."""
    fitnesses = np.asarray(fitnesses, dtype=np.float64)
    total_fitness = fitnesses.sum()
    if total_fitness <= 0 or len(fitnesses) == 0:
        return np.random.randint(0, max(len(fitnesses), 1), size=n)
    cum = np.cumsum(fitnesses)
    picks = np.random.uniform(0, total_fitness, size=n)
    idx = np.searchsorted(cum, picks, side="left")
    return np.clip(idx, 0, len(fitnesses) - 1)


def roulette_wheel_selection(motifs, fitnesses):
    idx = roulette_wheel_selection_batch(fitnesses, 1)[0]
    return motifs[idx]


def one_point_crossover(parent_motif_1, parent_motif_2):
    length_child_motif = random.sample([len(parent_motif_1), len(parent_motif_2)], 1)[0]
    fragment_pool = list(set(parent_motif_1 + parent_motif_2))
    length_child_motif = min(length_child_motif, len(fragment_pool))
    child_motif = random.sample(fragment_pool, length_child_motif)
    return list(set(child_motif))


def mutate(fragment_space, motif, mutation_rate=0.05, min_frags=1, max_frags=2):
    for i in range(len(motif)):
        if random.random() < mutation_rate:
            random_frag = random.choice(fragment_space)
            if random_frag not in motif:
                if random.random() > 0.5:
                    motif[i] = random_frag
                else:
                    motif.append(random_frag)
    return list(set(motif))


def delete(motif, deletion_rate=0.8, min_frags=1, max_frags=2):
    for i in range(len(motif)):
        if random.random() < deletion_rate:
            if len(motif) > 1:
                del motif[i]
                return motif
            else:
                return motif
    return motif


# ─────────────────────────────────────────────────────────────────────────
# Main evolutionary search
#
# This is the single implementation of the algorithm — the Streamlit app
# calls this function directly (passing a `progress_callback` to drive its
# progress bar) instead of keeping a second, hand-duplicated copy of this
# loop in sync by hand.
# ─────────────────────────────────────────────────────────────────────────

def run_evolution(
    filename,
    query_smiles,
    input_type="smarts",
    n_generations=500,
    n_motifs=100,
    max_iterations=5,
    min_compounds=2,
    tp_base=2,
    fp_penalty=1,
    mass_weight=0,
    motif_weight=0.01,
    frag_input=True,
    loss_input=False,
    max_weight=250,
    min_weight=60,
    precision=2,
    count_threshold=1,
    n_elites=2,
    progress_callback=None,
):
    """
    Run the evolutionary substructure search.

    `loaded_specs`: pass already-loaded spectra to skip re-reading the file
    (useful if a caller already loaded them for a preview). This can
    include "decoy" spectra that deliberately do NOT match the query
    (e.g. same fragment pattern but a wrong CAS number) -- as long as
    `matches_only=False` is used internally (it is, below), those decoys
    stay in the spectrum pool and are scored as false positives whenever
    a candidate motif fits them, via `matching_ids` in `create_fragment_space`.
    `progress_callback(round_k, gen_i, n_generations)`, if given, is invoked
    after every generation so a caller can update a progress indicator
    without reimplementing the loop.
    """
    best_motif_specs = []
    best_motifs = []
    stop_reason = None

    loaded_specs = list(load_and_check_spectra(filename))

    k = 0
    while True:
        k += 1
        if k > max_iterations:
            stop_reason = f"reached the max rounds limit ({max_iterations})"
            k -= 1
            break

        if len(loaded_specs) == 0:
            stop_reason = "no spectra left to search"
            k -= 1
            break

        matching_specs, specs, fragment_space, smiles, matching_smiles, precomputed_peaks, matching_ids = create_fragment_space(
            loaded_specs,
            query_smiles,
            input_type=input_type,
            max_weight=max_weight,
            min_weight=min_weight,
            frag_input=frag_input,
            loss_input=loss_input,
            matches_only=False,  # keep decoys/non-matches around for fitness scoring
            precision=precision,
            count_threshold=count_threshold,
        )

        if len(matching_specs) <= min_compounds:
            stop_reason = (
                f"round {k} only had {len(matching_specs)} compound(s) left matching the query — "
                f"at or below min_compounds ({min_compounds})"
            )
            k -= 1
            break

        if len(fragment_space) < min_compounds:
            stop_reason = (
                f"round {k} only found {len(fragment_space)} candidate fragment(s) shared across "
                f"{len(matching_specs)} matching compound(s) — below min_compounds ({min_compounds})"
            )
            k -= 1
            break

        motifs = initialize_random_motifs(fragment_space, n_motifs=n_motifs, min_frags=2, max_frags=5)

        # Built once per round, reused for every generation's fitness call
        # below via `_cache` — this used to be rebuilt (implicitly, via
        # Python set operations) on every single generation.
        cache = {}
        spec_mat, frag_index, is_match = _vectorize_specs(
            specs, matching_ids, precomputed_peaks, fragment_space
        )
        cache["spec_mat"], cache["frag_index"], cache["is_match"] = spec_mat, frag_index, is_match

        for gen in tqdm(range(n_generations)):
            fitnesses = fitness_function(
                motifs, matching_ids, specs, precomputed_peaks,
                tp_base, fp_penalty, mass_weight, motif_weight,
                fragment_space=fragment_space, _cache=cache,
            )
            elites = get_elites(motifs, fitnesses, num_elites=n_elites)

            n_children = max(n_motifs - n_elites, 0)
            next_gen_motifs = []
            if n_children:
                parent_idx = roulette_wheel_selection_batch(fitnesses, n_children * 2)
                for a, b in zip(parent_idx[0::2], parent_idx[1::2]):
                    child = one_point_crossover(motifs[a], motifs[b])
                    child = mutate(fragment_space, child, mutation_rate=0.05)
                    next_gen_motifs.append(child)

            next_gen_motifs.extend(elites)
            motifs = next_gen_motifs

            if progress_callback is not None:
                progress_callback(k, gen, n_generations)

        

        final_fitnesses = fitness_function(
            motifs, matching_ids, specs, precomputed_peaks,
            tp_base, fp_penalty, mass_weight, motif_weight,
            fragment_space=fragment_space, _cache=cache,
        )

        best_index = int(np.argmax(final_fitnesses))
        best_motif = motifs[best_index]
        best_fit = final_fitnesses[best_index]

        captured_this_round = []
        for spec in matching_specs:
            spec_frags = set(precomputed_peaks[id(spec)])
            if set(best_motif).issubset(spec_frags):
                best_motif_specs.append(spec)
                best_motifs.append(best_motif)
                captured_this_round.append(spec)

        if not captured_this_round:
            stop_reason = f"round {k} found a motif but it didn't match any compound closely enough to remove — stopping to avoid spinning in place"
            break

        # Remove only the exact spectra captured this round (by identity, not
        # by SMILES string) — matching by SMILES would wrongly remove every
        # other spectrum that also happens to have a missing/duplicate
        # SMILES value.
        captured_ids = set(id(spec) for spec in captured_this_round)
        loaded_specs = [spec for spec in loaded_specs if id(spec) not in captured_ids]

    if not best_motifs:
        if stop_reason is None:
            stop_reason = "no round produced a motif that matched enough compounds"
        print(f"No patterns found after {k} round(s): {stop_reason}")

    return best_motif_specs, best_motifs, k, stop_reason, "final_fitnesses"
