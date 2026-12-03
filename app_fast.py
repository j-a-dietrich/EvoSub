"""EvoSub – simple GUI for evolutionary substructure / pattern mining in MS/MS libraries.

Run with:   streamlit run app_fast.py
Needs evosub_fast.py in the same folder (used unchanged).
"""
import hashlib
import json
import math
import os
import random
import tempfile
import uuid
from collections import OrderedDict
from functools import lru_cache

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from streamlit_ketcher import st_ketcher

import evosub_fast as evo

# `use_container_width` was replaced by `width="stretch"` in newer Streamlit versions
try:
    _ver = tuple(int(x) for x in st.__version__.split(".")[:2])
except ValueError:
    _ver = (0, 0)
STRETCH = {"width": "stretch"} if _ver >= (1, 50) else {"use_container_width": True}


# ══════════════════════════════════════════════════════════════════════════════
# Helpers (no UI in here)
# ══════════════════════════════════════════════════════════════════════════════

# What the user is searching for  ->  engine input_type + help text
MODES = OrderedDict([
    ("Substructure", dict(
        type="smarts", field="SMILES of the substructure",
        help="A library spectrum is a hit if its structure **contains** one of these substructures.",
        placeholder="c1ccccc1C(=O)O\nC(=O)N")),
    ("Exact structure", dict(
        type="smiles", field="SMILES",
        help="A library spectrum is a hit if its SMILES is **identical** to one of these (text match).",
        placeholder="CC(=O)Oc1ccccc1C(=O)O")),
    ("Compound name", dict(
        type="compounds", field="compound names",
        help="A library spectrum is a hit if its compound name matches (upper/lower case ignored).",
        placeholder="Aspirin\nCaffeine")),
    ("CAS number", dict(
        type="cas", field="CAS numbers",
        help="A library spectrum is a hit if its CAS number matches.",
        placeholder="50-78-2\n58-08-2")),
    ("InChIKey", dict(
        type="inchikey", field="InChIKeys",
        help="A library spectrum is a hit if its full InChIKey matches.",
        placeholder="BSYNRYMUTXBXSQ-UHFFFAOYSA-N")),
])

UNIQUE_BASIS = {
    "smarts": "distinct structure (InChIKey skeleton calculated from the SMILES)",
    "smiles": "distinct structure (InChIKey skeleton calculated from the SMILES)",
    "inchikey": "distinct InChIKey skeleton",
    "cas": "distinct CAS number",
    "compounds": "distinct compound name",
}

# Defaults used when exporting a MotifDB json (taken from the mining notebook)
META_DEFAULTS = OrderedDict([
    ("motifset", "EvoSub SpecAlerts"),
    ("analysis_massspectrometer", "divers"),
    ("collision_energy", "divers"),
    ("other_information", "no"),
    ("sample_type", "public MS2 libraries"),
    ("massive_id", "no"),
    ("taxon_id", "no"),
    ("analysis_ionizationsource", "divers"),
    ("analysis_chromatographyandphase", "unknown"),
    ("analysis_polarity", "unknown"),
    ("paper_url", "no"),
    ("auto_annotation", "no"),
    ("property", "spectral alerts"),
])


def _norm(x):
    x = "" if x is None else str(x).strip().lower()
    return x or None


def _inchikey_block1(ik):
    ik = "" if ik is None else str(ik).strip().upper()
    block = ik.split("-")[0]
    return block if len(block) == 14 else None


@lru_cache(maxsize=None)
def _skeleton_from_smiles(smiles):
    """First block of the InChIKey (= connectivity skeleton), calculated from a SMILES."""
    if not smiles:
        return None
    mol = evo._mol_from_smiles_cached(smiles)
    if mol is None:
        return None
    try:
        ik = Chem.MolToInchiKey(mol)
    except Exception:
        return None
    return _inchikey_block1(ik)


def spec_info(spec):
    g = spec.get
    name = g("compound_name") or g("name") or g("title") or ""
    return {
        "name": str(name),
        "smiles": str(g("smiles") or ""),
        "cas": str(g("casno") or ""),
        "inchikey": str(g("inchikey") or ""),
        "precursor_mz": g("precursor_mz"),
    }


def structure_key(spec, input_type):
    """Identifier used to decide whether two spectra belong to the same structure.
    SMILES-based searches -> InChIKey calculated from the SMILES; otherwise CAS / name."""
    skel = _skeleton_from_smiles(spec.get("smiles"))
    ik = _inchikey_block1(spec.get("inchikey"))
    cas = _norm(spec.get("casno"))
    name = _norm(spec.get("compound_name") or spec.get("name"))
    order = {
        "smarts": [("ik", skel), ("ik", ik), ("cas", cas), ("name", name)],
        "smiles": [("ik", skel), ("ik", ik), ("cas", cas), ("name", name)],
        "inchikey": [("ik", ik), ("ik", skel), ("cas", cas), ("name", name)],
        "cas": [("cas", cas), ("ik", skel), ("ik", ik), ("name", name)],
        "compounds": [("name", name), ("ik", skel), ("ik", ik), ("cas", cas)],
    }[input_type]
    for kind, val in order:
        if val:
            return f"{kind}:{val}"
    return None


def group_by_structure(specs, idxs, input_type):
    """Group spectrum indices by unique structure. Largest groups first."""
    groups = OrderedDict()
    for i in idxs:
        key = structure_key(specs[i], input_type) or f"unidentified:{i}"
        groups.setdefault(key, []).append(i)
    out = []
    for key, members in groups.items():
        info = spec_info(specs[members[0]])
        out.append({"key": key, "members": members, "n_spectra": len(members), **info})
    out.sort(key=lambda g: -g["n_spectra"])
    return out


def parse_queries(text):
    seen, out = set(), []
    for line in (text or "").splitlines():
        line = line.strip()
        if line and line not in seen:
            seen.add(line)
            out.append(line)
    return out


def peak_value(peak):
    return float(peak[5:])  # "frag@123.45" / "loss@18.01"


@st.cache_resource(show_spinner="Reading spectra file…")
def load_spectra(sig, filename, _data):
    suffix = ".mgf" if filename.lower().endswith(".mgf") else ".msp"
    with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as f:
        f.write(_data)
        path = f.name
    try:
        return evo.load_and_check_spectra(path)
    finally:
        os.remove(path)


@st.cache_data(show_spinner="Searching your library for matches…")
def find_matches(sig, queries, input_type, _specs):
    compiled = evo._compile_query(list(queries), input_type)
    idx = [i for i, s in enumerate(_specs) if evo.check_presence(compiled, s, input_type)]
    per_query = {}
    if len(queries) <= 50:
        for q in queries:
            c = evo._compile_query([q], input_type)
            per_query[q] = sum(1 for s in _specs if evo.check_presence(c, s, input_type))
    return {"idx": idx, "per_query": per_query}


def analyze_patterns(specs, motifs, queries, input_type, p):
    """Score every distinct motif the engine returned against the WHOLE library.
    TP = matching spectra containing all peaks of the motif, FP = non-matching ones."""
    uniq = OrderedDict()
    for m in motifs:
        uniq.setdefault(tuple(sorted(m, key=lambda x: (x[:4], peak_value(x)))), None)

    needed = {pk for m in uniq for pk in m}
    index = {pk: set() for pk in needed}
    compiled = evo._compile_query(list(queries), input_type)
    match_idx = set()
    for i, s in enumerate(specs):
        if evo.check_presence(compiled, s, input_type):
            match_idx.add(i)
        peaks = evo.get_frags(s, p["precision"], p["frag_input"], p["loss_input"],
                              p["max_weight"], p["min_weight"])
        for pk in set(peaks):
            if pk in index:
                index[pk].add(i)

    patterns = []
    for n, motif in enumerate(uniq, start=1):
        hits = set.intersection(*(index[pk] for pk in motif)) if motif else set()
        tp = sorted(hits & match_idx)
        fp = sorted(hits - match_idx)
        tp_groups = group_by_structure(specs, tp, input_type)
        fp_groups = group_by_structure(specs, fp, input_type)
        for g in tp_groups:
            g["spec"] = specs[g["members"][0]]
        patterns.append({
            "n": n,
            "peaks": list(motif),
            "n_frag": sum(pk.startswith("frag") for pk in motif),
            "n_loss": sum(pk.startswith("loss") for pk in motif),
            "tp": len(tp),
            "tp_unique": len(tp_groups),
            "fp": len(fp),
            "fp_unique": len(fp_groups),
            "precision": (len(tp) / (len(tp) + len(fp))) if (tp or fp) else 0.0,
            "tp_groups": tp_groups,
            "fp_groups": [{k: v for k, v in g.items() if k != "members"} for g in fp_groups[:500]],
        })
    return patterns, len(match_idx)


# ── plotting ──────────────────────────────────────────────────────────────────

def _sticks(x, y0, y1):
    xs = np.full(len(x) * 3, np.nan)
    ys = np.full(len(x) * 3, np.nan)
    xs[0::3], xs[1::3] = x, x
    ys[0::3], ys[1::3] = y0, y1
    return xs, ys


def spectrum_figure(spec, peaks, precision):
    mz = np.asarray(spec.peaks.mz, dtype=float)
    it = np.asarray(spec.peaks.intensities, dtype=float)
    prec = spec.get("precursor_mz")
    tol = 0.5 * 10 ** (-precision) + 1e-9
    frags = np.array([peak_value(x) for x in peaks if x.startswith("frag")])
    losses = np.array([peak_value(x) for x in peaks if x.startswith("loss")])

    def near(values, targets):
        if len(targets) == 0 or len(values) == 0:
            return np.zeros(len(values), dtype=bool)
        return (np.abs(values[:, None] - targets[None, :]) <= tol).any(axis=1)

    frag_mask = near(mz, frags)
    loss_mask = near(float(prec) - mz, losses) if prec else np.zeros(len(mz), dtype=bool)

    fig = go.Figure()
    other = ~frag_mask
    if other.any():
        xs, ys = _sticks(mz[other], 0, it[other])
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#58a6ff", width=2),
                                 hoverinfo="skip", showlegend=False))
    if frag_mask.any():
        xs, ys = _sticks(mz[frag_mask], 0, it[frag_mask])
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#ff5858", width=3),
                                 hoverinfo="skip", showlegend=False))
    if loss_mask.any():
        xs = np.full(loss_mask.sum() * 3, np.nan)
        ys = np.full(loss_mask.sum() * 3, np.nan)
        xs[0::3], xs[1::3] = mz[loss_mask], float(prec)
        ys[0::3], ys[1::3] = it[loss_mask], it[loss_mask]
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines",
                                 line=dict(color="#dfcb1a", width=2, dash="dot"),
                                 hoverinfo="skip", showlegend=False))
    x_max = max(mz.max() if len(mz) else 0, float(prec) if prec else 0) + 10
    fig.update_xaxes(range=[0, x_max], title_text="m/z")
    fig.update_yaxes(title_text="Intensity")
    fig.update_layout(plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)",
                      font=dict(color="#8b949e"), margin=dict(l=10, r=10, t=6, b=36), height=190)
    return fig


@lru_cache(maxsize=1024)
def mol_svg(smiles):
    try:
        mol = evo._mol_from_smiles_cached(smiles)
        if mol is None:
            return ""
        d = rdMolDraw2D.MolDraw2DSVG(170, 120)
        d.DrawMolecule(mol)
        d.FinishDrawing()
        return d.GetDrawingText()
    except Exception:
        return ""


def chips(peaks):
    out = []
    for pk in peaks:
        kind = "frag" if pk.startswith("frag") else "loss"
        label = "fragment" if kind == "frag" else "loss"
        out.append(f"<span class='chip chip-{kind}'>{label} {peak_value(pk):g}</span>")
    return "".join(out)


# ── MotifDB json export (same layout as MassQL4MotifDB.store_motifDB) ─────────

NAN = float("nan")


def _isnan(x):
    return isinstance(x, float) and math.isnan(x)


def _motif_record(item, motif_id, meta):
    nf, nl = len(item["frags"]), len(item["losses"])
    return OrderedDict([
        ("scan", random.getrandbits(128)),
        ("frag_mz", list(item["frags"]) + [NAN] * nl),
        ("frag_intens", [1.0] * nf + [NAN] * nl),
        ("loss_mz", [NAN] * nf + list(item["losses"])),
        ("loss_intens", [NAN] * nf + [1.0] * nl),
        ("charge", meta["charge"]),
        ("ms2accuracy", meta["ms2accuracy"]),
        ("short_annotation", item["short_annotation"]),
        ("annotation", item["annotation"]),
        ("motif_id", motif_id),
        ("motifset", meta["motifset"]),
        ("ms1scan", 0),
        ("analysis_massspectrometer", meta["analysis_massspectrometer"]),
        ("collision_energy", meta["collision_energy"]),
        ("other_information", meta["other_information"]),
        ("scientific_name", item["annotation"]),
        ("sample_type", meta["sample_type"]),
        ("massive_id", meta["massive_id"]),
        ("taxon_id", meta["taxon_id"]),
        ("analysis_ionizationsource", meta["analysis_ionizationsource"]),
        ("analysis_chromatographyandphase", meta["analysis_chromatographyandphase"]),
        ("analysis_polarity", meta["analysis_polarity"]),
        ("paper_url", meta["paper_url"]),
        ("auto_annotation", meta["auto_annotation"]),
        ("property", meta["property"]),
    ])


def _ms1_record(rec):
    """MassQL needs one dummy ms1 row; the original code writes the last feature row."""
    n = len(rec["frag_mz"]) - 1
    keys = ["charge", "ms2accuracy", "short_annotation", "annotation", "auto_annotation",
            "motif_id", "motifset", "analysis_massspectrometer", "collision_energy",
            "other_information", "scientific_name", "sample_type", "massive_id", "taxon_id",
            "analysis_ionizationsource", "analysis_chromatographyandphase",
            "analysis_polarity", "paper_url", "property", "scan", "ms1scan"]
    out = OrderedDict([("frag_mz", rec["frag_mz"][n]), ("frag_intens", rec["frag_intens"][n]),
                       ("loss_mz", rec["loss_mz"][n]), ("loss_intens", rec["loss_intens"][n])])
    for k in keys:
        out[k] = rec[k]
    return out


def _signature(annotation, frags, losses):
    f = tuple(round(x, 4) for x in sorted(frags))
    l = tuple(round(x, 4) for x in sorted(losses))
    return (str(annotation), f, l)


def build_motifdb(items, meta, existing=None):
    """Append `items` to `existing` (a loaded MotifDB dict) or start a new one.
    Returns (db, n_added, n_skipped_duplicates)."""
    db = {"ms1": [], "ms2": []}
    if existing:
        db["ms1"] = list(existing.get("ms1", []))
        db["ms2"] = list(existing.get("ms2", []))

    ids, sigs = [], set()
    for r in db["ms2"]:
        try:
            ids.append(int(r.get("motif_id")))
        except (TypeError, ValueError):
            pass
        fr = [x for x in r.get("frag_mz", []) if x is not None and not _isnan(x)]
        lo = [x for x in r.get("loss_mz", []) if x is not None and not _isnan(x)]
        sigs.add(_signature(r.get("annotation"), fr, lo))
    next_id = (max(ids) + 1) if ids else (0 if not db["ms2"] else len(db["ms2"]))

    added = skipped = 0
    last = None
    for item in items:
        sig = _signature(item["annotation"], item["frags"], item["losses"])
        if sig in sigs:
            skipped += 1
            continue
        rec = _motif_record(item, next_id, meta)
        db["ms2"].append(rec)
        sigs.add(sig)
        last = rec
        next_id += 1
        added += 1
    if last is not None and not db["ms1"]:
        db["ms1"] = [_ms1_record(last)]
    return db, added, skipped


def parse_motifdb(raw):
    db = json.loads(raw)
    if not isinstance(db, dict) or "ms2" not in db:
        raise ValueError("This file has no 'ms2' section – is it a MotifDB json?")
    return db


# ══════════════════════════════════════════════════════════════════════════════
# UI
# ══════════════════════════════════════════════════════════════════════════════

def num_input(label, key, default, kind="int", lo=None, hi=None, help=None, errors=None):
    """Plain typed number field (no sliders / +- buttons). Returns None if invalid."""
    raw = st.text_input(label, value=str(default), key=f"num_{key}", help=help)
    try:
        val = int(raw.strip()) if kind == "int" else float(raw.strip().replace(",", "."))
    except ValueError:
        st.caption(f":red[⚠ please type {'a whole number' if kind == 'int' else 'a number'}]")
        if errors is not None:
            errors.append(label)
        return None
    if (lo is not None and val < lo) or (hi is not None and val > hi):
        rng = f"≥ {lo}" if hi is None else (f"≤ {hi}" if lo is None else f"between {lo} and {hi}")
        st.caption(f":red[⚠ must be {rng}]")
        if errors is not None:
            errors.append(label)
        return None
    return val


def step_header(n, title):
    st.markdown(f"<div class='step'>Step {n}</div>", unsafe_allow_html=True)
    st.subheader(title)


def main():
    st.set_page_config(page_title="EvoSub", page_icon="🧬", layout="wide")
    st.markdown("""
    <style>
      .block-container { max-width: 1100px; padding-top: 2.2rem; }
      .step { font-size:.72rem; letter-spacing:.15em; text-transform:uppercase; opacity:.55;
              margin-top:1.6rem; margin-bottom:-.6rem; }
      .chip { display:inline-block; padding:2px 10px; margin:2px 5px 2px 0; border-radius:12px;
              font-family:monospace; font-size:.8rem; }
      .chip-frag { background:rgba(255,88,88,.14); border:1px solid rgba(255,88,88,.45); }
      .chip-loss { background:rgba(223,203,26,.14); border:1px solid rgba(190,170,20,.5); }
      .molbox { background:#fff; border-radius:8px; padding:2px; display:inline-block; }
      .muted { opacity:.65; font-size:.85rem; }
    </style>
    """, unsafe_allow_html=True)

    ss = st.session_state
    ss.setdefault("results", None)
    ss.setdefault("run_id", 0)
    ss.setdefault("collection", [])

    st.title("🧬 EvoSub")
    st.markdown("<div class='muted'>Find fragment / neutral-loss patterns that are characteristic "
                "for a structure in your MS/MS library.</div>", unsafe_allow_html=True)
    with st.expander("How does it work?"):
        st.markdown(
            "1. Upload a spectra library and say which compounds you are looking for.\n"
            "2. An evolutionary algorithm searches for a set of peaks that is present in as many of "
            "these spectra as possible (**true positives**) and in as few other spectra as possible "
            "(**false positives**).\n"
            "3. Inspect the patterns and store the ones you like in a MotifDB json file."
        )

    # ── Step 1: spectra ───────────────────────────────────────────────────────
    step_header(1, "Upload your spectra library")
    up = st.file_uploader("MGF or MSP file", type=["mgf", "msp"], label_visibility="collapsed")
    specs, sig = None, None
    if up is not None:
        sig = f"{up.name}-{up.size}-{getattr(up, 'file_id', '')}"
        specs = load_spectra(sig, up.name, up.getvalue())
        st.caption(f"✅ **{len(specs):,}** spectra with a precursor m/z loaded from `{up.name}`")

    # ── Step 2: query ─────────────────────────────────────────────────────────
    step_header(2, "What are you looking for?")
    mode_name = st.radio("Search by", list(MODES), horizontal=True, label_visibility="collapsed")
    mode = MODES[mode_name]
    input_type = mode["type"]
    qkey = f"query_text_{input_type}"
    ss.setdefault(qkey, "")

    if input_type == "smarts":
        def _add_drawn(smiles):
            if smiles:
                lines = parse_queries(ss[qkey])
                if smiles not in lines:
                    ss[qkey] = "\n".join(lines + [smiles])

        with st.expander("✏️ Draw a structure instead"):
            drawn = st_ketcher("", height=380, molecule_format="SMILES", key="ketcher")
            st.button("➕ Add drawn structure to the list", on_click=_add_drawn, args=(drawn,),
                      disabled=not drawn,
                      help="Click 'Apply' in the editor first, then add the structure.")

    st.text_area(f"Enter {mode['field']} – one per line", key=qkey, height=110,
                 placeholder=mode["placeholder"])
    st.caption(mode["help"] + " With several lines, a spectrum counts if it matches **any** of them.")
    queries = parse_queries(ss[qkey])

    blockers = []
    if input_type in ("smarts",):
        bad = [q for q in queries if Chem.MolFromSmiles(q) is None]
        if bad:
            st.error("Not a valid SMILES: " + ", ".join(f"`{b}`" for b in bad))
            blockers.append("fix the invalid SMILES")

    # Input preview: what does the query hit in the library?
    match_idx, n_matched = [], 0
    if specs is not None and queries and not blockers:
        found = find_matches(sig, tuple(queries), input_type, specs)
        match_idx = found["idx"]
        n_matched = len(match_idx)
        groups = group_by_structure(specs, match_idx, input_type)
        c1, c2, c3 = st.columns(3)
        c1.metric("Spectra in library", f"{len(specs):,}")
        c2.metric("Matching spectra", f"{n_matched:,}")
        c3.metric("Unique matching structures", f"{len(groups):,}",
                  help=f"Unique = {UNIQUE_BASIS[input_type]}")
        if found["per_query"]:
            hit = sum(1 for v in found["per_query"].values() if v)
            with st.expander(f"Query entries with a hit: {hit} of {len(queries)}", expanded=hit < len(queries)):
                st.dataframe(pd.DataFrame({"Query": list(found["per_query"]),
                                           "Matching spectra": list(found["per_query"].values())}),
                             hide_index=True, **STRETCH)
        if groups:
            with st.expander(f"Which structures matched? ({len(groups):,})"):
                st.dataframe(pd.DataFrame([{"Name": g["name"], "SMILES": g["smiles"], "CAS": g["cas"],
                                            "Spectra": g["n_spectra"]} for g in groups]),
                             hide_index=True, **STRETCH)
        else:
            st.warning("No spectrum in your library matches this query.")

    # ── Step 3: settings ──────────────────────────────────────────────────────
    step_header(3, "Settings")
    perr = []
    with st.expander("⚙️ Adjust settings (the defaults are a good start)"):
        st.markdown("**Search effort**")
        a, b, c = st.columns(3)
        with a:
            n_generations = num_input("Generations", "gen", 500, "int", 1, help="How long the evolution runs.", errors=perr)
            n_motifs = num_input("Patterns per generation", "pop", 100, "int", 2, help="Population size.", errors=perr)
        with b:
            max_iterations = num_input("Rounds (max. number of patterns)", "rounds", 1, "int", 1, errors=perr,
                                       help="After each round the spectra explained by the best pattern are removed "
                                            "and the search is repeated on the rest, giving you a further pattern.")
            min_compounds = num_input("Stop when ≤ this many matching spectra remain", "minc", 1, "int", 0, errors=perr)
        with c:
            n_elites = num_input("Best patterns carried over unchanged", "elite", 2, "int", 0, errors=perr)
            count_threshold = num_input("Peak must occur in more than … matching spectra", "cnt", 1, "int", 0, errors=perr,
                                        help="Peaks rarer than this are not used to build patterns.")

        st.markdown("**Peaks**")
        a, b, c = st.columns(3)
        with a:
            min_weight = num_input("Min m/z", "minmz", 50, "float", 0, errors=perr)
            max_weight = num_input("Max m/z", "maxmz", 250, "float", 0, errors=perr,
                                   help="Only fragment peaks inside this window are used (neutral losses are not limited).")
        with b:
            precision = num_input("Decimals of m/z", "prec", 2, "int", 0, 6, errors=perr,
                                  help="Peaks are rounded to this many decimals before they are compared.")
        with c:
            frag_input = st.checkbox("Use fragments", value=True)
            loss_input = st.checkbox("Use neutral losses", value=True)

        st.markdown("**Scoring**")
        a, b, c = st.columns(3)
        with a:
            tp_base = num_input("Reward per true positive", "tp", 27, "float", errors=perr)
        with b:
            fp_penalty = num_input("Penalty per false positive", "fp", 4, "float", errors=perr)
        with c:
            motif_weight = num_input("Bonus per peak in a pattern", "mw", 0.001, "float", errors=perr,
                                     help="Small values favour longer (more specific) patterns.")
        if not perr:
            st.latex(rf"\text{{fitness}} = TP \cdot \left({tp_base} + {motif_weight} \cdot n_{{peaks}}\right) - FP \cdot {fp_penalty}")
        st.caption("TP = matching spectra that contain **every** peak of the pattern · "
                   "FP = other spectra that also contain every peak of the pattern. "
                   "(Scores are shifted to be non-negative for the selection step; the ranking is unchanged.)")

    # ── Run ───────────────────────────────────────────────────────────────────
    if specs is None:
        blockers.append("upload a spectra file")
    if not queries:
        blockers.append("enter what you are looking for")
    if perr:
        blockers.append("fix the highlighted settings")
    else:
        if not frag_input and not loss_input:
            blockers.append("select fragments and/or neutral losses")
        if min_weight >= max_weight:
            blockers.append("min m/z must be smaller than max m/z")
        if n_elites > n_motifs:
            blockers.append("'best patterns carried over' cannot exceed 'patterns per generation'")
        if specs is not None and queries and n_matched and n_matched <= min_compounds:
            blockers.append(f"only {n_matched} matching spectra – lower 'Stop when ≤ this many matching spectra remain'")
    if specs is not None and queries and not n_matched and "fix the invalid SMILES" not in blockers:
        blockers.append("no spectrum matches your query")

    st.write("")
    run = st.button("🚀 Find patterns", type="primary", disabled=bool(blockers))
    if blockers:
        st.caption("To start: " + " · ".join(blockers) + ".")

    if run:
        params = dict(
            n_generations=n_generations, n_motifs=n_motifs, max_iterations=max_iterations,
            min_compounds=min_compounds, tp_base=tp_base, fp_penalty=fp_penalty,
            motif_weight=motif_weight, frag_input=frag_input, loss_input=loss_input,
            max_weight=max_weight, min_weight=min_weight, precision=precision,
            count_threshold=count_threshold, n_elites=n_elites,
        )
        bar = st.progress(0, text="🧬 Starting evolution…")
        step = max(1, n_generations // 100)

        def _progress(round_k, gen_i, n_gens):
            if gen_i % step == 0 or gen_i + 1 == n_gens:
                bar.progress(min((gen_i + 1) / n_gens, 1.0),
                             text=f"🧬 Round {round_k} · generation {gen_i + 1}/{n_gens}")

        out = evo.run_evolution(
            filename=list(specs), query_smiles=queries, input_type=input_type,
            mass_weight=0, progress_callback=_progress, **params,
        )
        _, best_motifs, k, stop_reason = out[:4]
        bar.progress(1.0, text="Scoring patterns against the whole library…")
        patterns, n_match_total = analyze_patterns(specs, best_motifs, queries, input_type, params)
        bar.empty()
        ss.run_id += 1
        ss.results = dict(
            run_id=ss.run_id, patterns=patterns, rounds=k, stop_reason=stop_reason,
            params=params, queries=queries, input_type=input_type, mode=mode_name,
            n_library=len(specs), n_matching=n_match_total, precision=precision,
            filename=up.name,
        )

    # ── Results ───────────────────────────────────────────────────────────────
    res = ss.results
    if res:
        render_results(res)

    if ss.collection or res:
        render_export()


def render_results(res):
    step_header(4, "Results")
    patterns = res["patterns"]
    rid = res["run_id"]
    first_query = res["queries"][0]

    if not patterns:
        st.warning(
            "**No pattern found.**"
            + (f" The search stopped because {res['stop_reason']}." if res["stop_reason"] else "")
            + "\n\nThings to try: lower *Stop when ≤ … matching spectra remain*, "
              "increase *Generations*, widen the m/z window, or reduce *Decimals of m/z*."
        )
        return

    st.success(f"Found **{len(patterns)}** pattern(s) in {res['rounds']} round(s) · "
               f"{res['n_matching']:,} of {res['n_library']:,} spectra match the query. "
               f"Scores below are calculated on the whole library.")
    if res["stop_reason"]:
        st.caption(f"Stopped because {res['stop_reason']}.")

    for pat in patterns:
        with st.container(border=True):
            st.markdown(f"#### Pattern {pat['n']}")
            st.markdown(chips(pat["peaks"]), unsafe_allow_html=True)

            m1, m2, m3, m4 = st.columns(4)
            m1.metric("True positives", f"{pat['tp']:,}", help="Matching spectra that contain the whole pattern.")
            m2.metric("… unique structures", f"{pat['tp_unique']:,}",
                      help=f"Unique = {UNIQUE_BASIS[res['input_type']]}")
            m3.metric("False positives", f"{pat['fp']:,}",
                      help="Non-matching spectra that also contain the whole pattern.")
            m4.metric("Precision", f"{100 * pat['precision']:.1f} %")

            # save to collection
            s1, s2 = st.columns([4, 1], vertical_alignment="bottom")
            ann = s1.text_input("Name for this pattern (annotation)", value=first_query,
                                key=f"ann_{rid}_{pat['n']}")
            s2.button("➕ Add to collection", key=f"add_{rid}_{pat['n']}", **STRETCH,
                      on_click=add_to_collection, args=(pat, ann, first_query))

            # unique true positives
            shown_key = f"shown_{rid}_{pat['n']}"
            st.session_state.setdefault(shown_key, 10)
            groups = pat["tp_groups"]
            with st.expander(f"Unique matching structures ({len(groups):,})", expanded=pat["n"] == 1):
                for gi, g in enumerate(groups[:st.session_state[shown_key]]):
                    c_left, c_right = st.columns([3, 7])
                    with c_left:
                        st.markdown(f"**{g['name'] or '—'}**")
                        if g["smiles"]:
                            svg = mol_svg(g["smiles"])
                            if svg:
                                st.markdown(f"<div class='molbox'>{svg}</div>", unsafe_allow_html=True)
                            st.code(g["smiles"], language=None)
                        bits = []
                        if g["cas"]:
                            bits.append(f"CAS {g['cas']}")
                        bits.append(f"{g['n_spectra']} spectrum/spectra")
                        st.caption(" · ".join(bits))
                    with c_right:
                        st.plotly_chart(spectrum_figure(g["spec"], pat["peaks"], res["precision"]),
                                        **STRETCH, key=f"pl_{rid}_{pat['n']}_{gi}",
                                        config={"displayModeBar": False})
                    st.divider()
                remaining = len(groups) - st.session_state[shown_key]
                if remaining > 0:
                    if st.button(f"Show {min(10, remaining)} more ({remaining:,} left)",
                                 key=f"more_{rid}_{pat['n']}"):
                        st.session_state[shown_key] += 10
                        st.rerun()

            if pat["fp"]:
                with st.expander(f"False positives ({pat['fp']:,} spectra · {pat['fp_unique']:,} unique structures)"):
                    st.dataframe(pd.DataFrame([{"Name": g["name"], "SMILES": g["smiles"], "CAS": g["cas"],
                                                "Spectra": g["n_spectra"]} for g in pat["fp_groups"]]),
                                 hide_index=True, **STRETCH)
                    if pat["fp_unique"] > len(pat["fp_groups"]):
                        st.caption(f"Showing the first {len(pat['fp_groups'])} structures.")

    report = {
        "library": res["filename"], "search_type": res["mode"], "queries": res["queries"],
        "settings": res["params"],
        "patterns": [{
            "pattern": p["n"], "peaks": p["peaks"], "true_positives": p["tp"],
            "unique_true_positives": p["tp_unique"], "false_positives": p["fp"],
            "precision": p["precision"],
            "unique_structures": [{k: g[k] for k in ("name", "smiles", "cas", "inchikey", "n_spectra")}
                                  for g in p["tp_groups"]],
        } for p in patterns],
    }
    st.download_button("📥 Download report (json)", data=json.dumps(report, indent=2),
                       file_name="evosub_report.json", mime="application/json")


def add_to_collection(pat, annotation, default_short):
    frags = sorted(peak_value(p) for p in pat["peaks"] if p.startswith("frag"))
    losses = sorted(peak_value(p) for p in pat["peaks"] if p.startswith("loss"))
    st.session_state.collection.append({
        "uid": uuid.uuid4().hex[:8],
        "annotation": (annotation or default_short).strip(),
        "short_annotation": default_short,
        "frags": frags, "losses": losses,
    })
    st.toast(f"Pattern {pat['n']} added to the collection")


def render_export():
    ss = st.session_state
    step_header(5, "Save patterns as MotifDB json")
    items = ss.collection
    if not items:
        st.info("Use **➕ Add to collection** on the patterns you want to keep. The collection is kept "
                "when you start a new search, so patterns from different runs can go into the same file.")
        return

    st.caption("Your collection (edit the names if you like):")
    for it in list(items):
        c1, c2, c3, c4 = st.columns([3, 3, 2, 1], vertical_alignment="bottom")
        it["annotation"] = c1.text_input("Annotation", it["annotation"], key=f"c_ann_{it['uid']}")
        it["short_annotation"] = c2.text_input("Short annotation (e.g. SMILES)", it["short_annotation"],
                                               key=f"c_short_{it['uid']}")
        c3.markdown(f"<div class='muted'>{len(it['frags'])} fragment(s)<br>{len(it['losses'])} loss(es)</div>",
                    unsafe_allow_html=True)
        if c4.button("✕", key=f"c_rm_{it['uid']}", help="Remove from collection"):
            items.remove(it)
            st.rerun()

    with st.expander("Metadata (defaults from the mining notebook – change if needed)"):
        errs = []
        a, b = st.columns(2)
        with a:
            charge = num_input("charge", "m_charge", 1, "int", errors=errs)
        with b:
            acc = num_input("ms2accuracy", "m_acc", 0.005, "float", 0, errors=errs)
        meta = {"charge": charge, "ms2accuracy": acc}
        cols = st.columns(2)
        for i, (k, v) in enumerate(META_DEFAULTS.items()):
            meta[k] = cols[i % 2].text_input(k, value=v, key=f"meta_{k}")

    target = st.radio("Where should the patterns go?",
                      ["New file", "Append to an uploaded MotifDB json", "Append to a file on this computer"],
                      horizontal=True)
    existing, local_path, fname = None, None, "EvoSub_SpecAlerts.json"
    ok = not errs
    if target == "Append to an uploaded MotifDB json":
        f = st.file_uploader("Existing MotifDB json", type=["json"], key="existing_db")
        if f is not None:
            try:
                existing = parse_motifdb(f.getvalue().decode("utf-8"))
                fname = f.name
                st.caption(f"Existing file contains {len(existing['ms2'])} motif(s); new ones are appended.")
            except Exception as e:
                st.error(f"Could not read the file: {e}")
                ok = False
        else:
            ok = False
    elif target == "Append to a file on this computer":
        local_path = st.text_input("File path", value="EvoSub_SpecAlerts.json",
                                   help="Created if it does not exist yet. Only works if EvoSub runs on your own computer.")
        if os.path.exists(local_path):
            try:
                with open(local_path, "r") as fh:
                    existing = parse_motifdb(fh.read())
                st.caption(f"Existing file contains {len(existing['ms2'])} motif(s); new ones are appended.")
            except Exception as e:
                st.error(f"Could not read the file: {e}")
                ok = False
        else:
            st.caption("File does not exist yet – it will be created.")
        ok = ok and bool(local_path.strip())
    else:
        fname = st.text_input("File name", value=fname)

    if not ok:
        return
    db, n_added, n_skipped = build_motifdb(items, meta, existing)
    if n_skipped:
        st.caption(f"{n_skipped} pattern(s) are already in the file (same name and peaks) and will be skipped.")
    payload = json.dumps(db)  # NaN placeholders are written exactly like the original MassQL4MotifDB does

    if local_path is not None:
        if st.button(f"💾 Save {n_added} pattern(s) to file", disabled=n_added == 0):
            with open(local_path, "w") as fh:
                fh.write(payload)
            st.success(f"Saved – {len(db['ms2'])} motif(s) now in `{local_path}`.")
    else:
        st.download_button(f"📥 Download MotifDB json ({len(db['ms2'])} motif(s), {n_added} new)",
                           data=payload, file_name=fname or "EvoSub_SpecAlerts.json",
                           mime="application/json", disabled=n_added == 0)


main()
