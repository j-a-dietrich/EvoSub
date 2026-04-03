import streamlit as st
from streamlit_ketcher import st_ketcher
from collections import Counter
import plotly.graph_objects as go


from evosub import *

# ── Page config ──────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="EvoSub",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Custom CSS ────────────────────────────────────────────────────────────────
st.markdown("""
<style>
  @import url('https://fonts.googleapis.com/css2?family=Space+Mono:wght@400;700&family=DM+Sans:wght@300;400;500;600&display=swap');

  :root {
    --bg:       #0d1117;
    --surface:  #161b22;
    --border:   #30363d;
    --accent:   #39d353;
    --accent2:  #58a6ff;
    --warn:     #f78166;
    --text:     #e6edf3;
    --muted:    #8b949e;
  }

  html, body, [class*="css"] {
    font-family: 'DM Sans', sans-serif;
    background-color: var(--bg);
    color: var(--text);
  }

  /* Sidebar */
  section[data-testid="stSidebar"] {
    background: var(--surface);
    border-right: 1px solid var(--border);
    padding-top: 0 !important;
  }
  section[data-testid="stSidebar"] > div { padding: 0 !important; }

  /* Main */
  .block-container { padding: 2rem 2.5rem !important; max-width: 1200px; }

  /* Headings */
  h1, h2, h3 { font-family: 'Space Mono', monospace !important; }

  /* Inputs */
  textarea, input[type="text"] {
    background: var(--bg) !important;
    border: 1px solid var(--border) !important;
    color: var(--text) !important;
    border-radius: 6px !important;
    font-family: 'Space Mono', monospace !important;
    font-size: 0.8rem !important;
  }

  /* File uploader */
  [data-testid="stFileUploader"] {
    background: var(--bg) !important;
    border: 1px dashed var(--border) !important;
    border-radius: 8px !important;
  }

  /* Buttons */
  div.stButton > button {
    background: var(--accent) !important;
    color: #0d1117 !important;
    font-family: 'Space Mono', monospace !important;
    font-weight: 700 !important;
    font-size: 0.85rem !important;
    border: none !important;
    border-radius: 6px !important;
    padding: 0.6rem 1.4rem !important;
    transition: all 0.2s ease !important;
  }
  div.stButton > button:hover {
    background: #4ae363 !important;
    transform: translateY(-1px);
    box-shadow: 0 4px 16px rgba(57,211,83,0.3) !important;
  }
  div.stButton > button.secondary {
    background: transparent !important;
    color: var(--accent2) !important;
    border: 1px solid var(--accent2) !important;
  }

  /* Tabs */
  .stTabs [data-baseweb="tab-list"] {
    background: var(--bg) !important;
    border-bottom: 1px solid var(--border) !important;
    gap: 0;
  }
  .stTabs [data-baseweb="tab"] {
    font-family: 'Space Mono', monospace !important;
    font-size: 0.78rem !important;
    color: var(--muted) !important;
    background: transparent !important;
    border: none !important;
    padding: 0.6rem 1rem !important;
  }
  .stTabs [aria-selected="true"] {
    color: var(--accent) !important;
    border-bottom: 2px solid var(--accent) !important;
  }

  /* Cards */
  .evo-card {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 1.2rem 1.4rem;
    margin-bottom: 1rem;
  }
  .evo-card-accent {
    border-left: 3px solid var(--accent);
  }
  .evo-card-blue {
    border-left: 3px solid var(--accent2);
  }

  /* Status badge */
  .badge {
    display: inline-block;
    font-family: 'Space Mono', monospace;
    font-size: 0.7rem;
    padding: 2px 8px;
    border-radius: 20px;
    font-weight: 700;
  }
  .badge-green { background: rgba(57,211,83,0.15); color: var(--accent); }
  .badge-blue  { background: rgba(88,166,255,0.15); color: var(--accent2); }
  .badge-red   { background: rgba(247,129,102,0.15); color: var(--warn); }

  /* DNA helix animation in sidebar header */
  .sidebar-header {
    background: linear-gradient(135deg, #1a2332 0%, #0d1117 100%);
    padding: 1.5rem 1rem 1rem;
    border-bottom: 1px solid var(--border);
    text-align: center;
  }
  .dna-title {
    font-family: 'Space Mono', monospace;
    font-size: 1.3rem;
    font-weight: 700;
    color: var(--accent);
    letter-spacing: 2px;
  }
  .dna-subtitle {
    font-size: 0.72rem;
    color: var(--muted);
    margin-top: 2px;
    letter-spacing: 1px;
  }

  /* Section labels */
  .section-label {
    font-family: 'Space Mono', monospace;
    font-size: 0.68rem;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 2px;
    margin-bottom: 0.5rem;
    margin-top: 1.2rem;
  }

  /* Result row */
  .result-row {
    display: flex;
    align-items: center;
    gap: 1rem;
    padding: 0.7rem 1rem;
    border-radius: 6px;
    border: 1px solid var(--border);
    margin-bottom: 0.5rem;
    background: var(--bg);
    font-size: 0.85rem;
  }
  .result-row:hover { border-color: var(--accent); }

  /* Progress-bar style */
  .evo-progress {
    height: 6px;
    border-radius: 3px;
    background: var(--border);
    overflow: hidden;
    margin-top: 4px;
  }
  .evo-progress-fill {
    height: 100%;
    border-radius: 3px;
    background: linear-gradient(90deg, var(--accent), var(--accent2));
  }

  /* Hide default streamlit elements */
  #MainMenu, footer, header { visibility: hidden; }
  .stDeployButton { display: none; }
  [data-testid="stStatusWidget"] { display: none; }
</style>
""", unsafe_allow_html=True)

# ── Evolution quotes ──────────────────────────────────────────────────────────
EVO_QUOTES = [
    ("Designed to explore patterns in tandem mass spectrometry", "Joaldi Entertainment"),
]

# ── Session state ─────────────────────────────────────────────────────────────
if "run_clicked" not in st.session_state:
    st.session_state.run_clicked = False
if "smiles_list" not in st.session_state:
    st.session_state.smiles_list = []
if "input_type" not in st.session_state:
    st.session_state.input_type = "smarts"
if "uploaded_spectra" not in st.session_state:
    st.session_state.uploaded_spectra = None
if "ketcher_smiles" not in st.session_state:
    st.session_state.ketcher_smiles = ""
if "n_generations" not in st.session_state:
    st.session_state.n_generations = 100
if "n_motifs" not in st.session_state:
    st.session_state.motifs = 50
if "precsion" not in st.session_state:
    st.session_state.precision = 2
if "min_weight" not in st.session_state:
    st.session_state.min_weight = 60
if "max_weight" not in st.session_state:
    st.session_state.max_weight = 500
if "tp_base" not in st.session_state:
    st.session_state.tp_base = 1
if "motif_weight" not in st.session_state:
    st.session_state.motif_weight = 1
if "mass_weight" not in st.session_state:
    st.session_state.mass_weight = 0
if "fn_penalty" not in st.session_state:
    st.session_state.fn_penalty = 1

# ── SIDEBAR ───────────────────────────────────────────────────────────────────
with st.sidebar:
    st.markdown("""
    <div class="sidebar-header">
      <div style="font-size:2.2rem; margin-bottom:4px;">🧬</div>
      <div class="dna-title">EvoSub</div>
      <div class="dna-subtitle">substructure mining engine</div>
      <div style="margin-top:10px;">
        <span class="badge badge-green">v0.1</span>
        &nbsp;
        <span class="badge badge-blue">BETA</span>
      </div>
    </div>
    """, unsafe_allow_html=True)

    st.markdown('<div class="section-label">// query structure</div>', unsafe_allow_html=True)

    # Tabs: Draw / SMILES / List
    tab_draw, tab_smiles, tab_list1, tab_list2, tab_list3 = st.tabs(["✏️ Draw", "🔤 SMARTS", "📋 SMILES", "📋 Compounds", "📋 CAS"])

    with tab_draw:
        st.markdown("<div style='margin-top:6px;'></div>", unsafe_allow_html=True)
        drawn_smiles = st_ketcher(
            st.session_state.ketcher_smiles,
            height=400,
            molecule_format="SMILES",
        )
        if drawn_smiles and drawn_smiles != st.session_state.ketcher_smiles:
            st.session_state.ketcher_smiles = drawn_smiles

        if st.session_state.ketcher_smiles:
            st.markdown(
                f"<div style='font-family:monospace; font-size:0.75rem; color:#39d353; "
                f"background:#0d1117; border:1px solid #30363d; border-radius:4px; "
                f"padding:6px 10px; margin-top:4px; word-break:break-all;'>"
                f"{st.session_state.ketcher_smiles}</div>",
                unsafe_allow_html=True,
            )
            if st.button("➕ Add drawn structure to queue", key="add_drawn"):
                if st.session_state.ketcher_smiles not in st.session_state.smiles_list:
                    st.session_state.smiles_list.append(st.session_state.ketcher_smiles)
                    st.success("Structure added to queue!")
                else:
                    st.info("Already in queue.")
        else:
            st.caption("Draw a structure above — click Apply to confirm, then add to queue")

    with tab_smiles:
        st.markdown("<div style='margin-top:8px;'></div>", unsafe_allow_html=True)
        smiles_input = st.text_input(
            label="SMILES string",
            placeholder="e.g. CC(=O)Oc1ccccc1C(=O)O",
            label_visibility="collapsed",
            key="single_smiles"
        )
        if smiles_input:
            if smiles_input not in st.session_state.smiles_list:
                if st.button("➕ Add to query", key="add_smiles"):
                    st.session_state.smiles_list.append(smiles_input)
                    st.session_state.input_type = "smarts"
                    st.success("Added!")
        st.caption("Paste any valid SMILES string")

    with tab_list1:
        st.markdown("<div style='margin-top:8px;'></div>", unsafe_allow_html=True)
        bulk_smiles = st.text_area(
            label="SMILES list",
            placeholder="One SMILES per line:\nCCO\nCC(=O)Oc1ccccc1C(=O)O\nC1=CC=CC=C1",
            height=140,
            label_visibility="collapsed",
            key="bulk_smiles"
        )
        if bulk_smiles.strip():
            lines = [l.strip() for l in bulk_smiles.strip().split("\n") if l.strip()]
            st.caption(f"📊 {len(lines)} structure(s) detected")
            if st.button("✅ Use this list", key="use_list"):
                st.session_state.smiles_list = lines
                st.session_state.input_type = "smiles"
                st.success(f"Loaded {len(lines)} SMILES")

    with tab_list2:
        st.markdown("<div style='margin-top:8px;'></div>", unsafe_allow_html=True)
        bulk_compounds = st.text_area(
            label="Compound list",
            placeholder="One SMILES per line:\nCCO\nCC(=O)Oc1ccccc1C(=O)O\nC1=CC=CC=C1",
            height=140,
            label_visibility="collapsed",
            key="bulk_compounds"
        )
        if bulk_compounds.strip():
            lines = [l.strip() for l in bulk_compounds.strip().split("\n") if l.strip()]
            st.caption(f"📊 {len(lines)} structure(s) detected")
            if st.button("✅ Use this list", key="use_list"):
                st.session_state.smiles_list = lines
                st.session_state.input_type = "compounds"
                st.success(f"Loaded {len(lines)} SMILES")

    with tab_list3:
        st.markdown("<div style='margin-top:8px;'></div>", unsafe_allow_html=True)
        bulk_cas = st.text_area(
            label="CAS list",
            placeholder="One SMILES per line:\nCCO\nCC(=O)Oc1ccccc1C(=O)O\nC1=CC=CC=C1",
            height=140,
            label_visibility="collapsed",
            key="bulk_cas"
        )
        if bulk_cas.strip():
            lines = [l.strip() for l in bulk_cas.strip().split("\n") if l.strip()]
            st.caption(f"📊 {len(lines)} structure(s) detected")
            if st.button("✅ Use this list", key="use_list"):
                st.session_state.smiles_list = lines
                st.session_state.input_type = "cas"
                st.success(f"Loaded {len(lines)} SMILES")

    # Show current SMILES queue
    if st.session_state.smiles_list:
        st.markdown('<div class="section-label">// query queue</div>', unsafe_allow_html=True)
        for i, sm in enumerate(st.session_state.smiles_list[:5]):
            col1, col2 = st.columns([5, 1])
            with col1:
                st.markdown(f"<code style='font-size:0.7rem; color:#58a6ff;'>{sm[:28]}{'…' if len(sm)>28 else ''}</code>", unsafe_allow_html=True)
            with col2:
                if st.button("✕", key=f"rm_{i}", help="Remove"):
                    st.session_state.smiles_list.pop(i)
                    st.rerun()
        if len(st.session_state.smiles_list) > 5:
            st.caption(f"+ {len(st.session_state.smiles_list)-5} more…")
        if st.button("🗑 Clear all", key="clear_all"):
            st.session_state.smiles_list = []
            st.session_state.input_type = "smarts"
            st.rerun()

    # ── Spectra file upload ──
    st.markdown('<div class="section-label">// spectra file</div>', unsafe_allow_html=True)
    uploaded_file = st.file_uploader(
        label="Upload MGF or MSP file",
        type=["mgf", "msp"],
        label_visibility="collapsed",
        help="Supports .mgf (Mascot Generic Format) and .msp (NIST format)",
        key="spectra_upload"
    )

    if uploaded_file:
        st.session_state.uploaded_spectra = uploaded_file
        size_kb = len(uploaded_file.getvalue()) / 1024
        ext = uploaded_file.name.split(".")[-1].upper()
        st.markdown(f"""
        <div style='background:#0d1117; border:1px solid #30363d; border-left:3px solid #39d353;
                    border-radius:6px; padding:8px 12px; font-size:0.75rem; margin-top:4px;'>
          <span class="badge badge-green">{ext}</span>&nbsp;
          <code style='color:#e6edf3;'>{uploaded_file.name}</code><br>
          <span style='color:#8b949e;'>{size_kb:.1f} KB uploaded</span>
        </div>
        """, unsafe_allow_html=True)

    # ── Run button ──
    st.markdown('<div class="section-label">// execute</div>', unsafe_allow_html=True)
    
    # Check readiness
    has_structure = bool(st.session_state.smiles_list) or bool(st.session_state.get("single_smiles"))
    has_spectra = st.session_state.uploaded_spectra is not None

    if not (has_structure or has_spectra):
        st.markdown("""
        <div style='font-size:0.72rem; color:#8b949e; padding:6px 0; font-family:monospace;'>
          ⚠ Add a structure and/or upload a spectra file to begin.
        </div>
        """, unsafe_allow_html=True)

    run_clicked = st.button("🚀 EVOLVE & ANNOTATE", use_container_width=True, key="run_btn")
    if run_clicked:
        st.session_state.run_clicked = True

    # ── Footer quote ──
    quote, author = random.choice(EVO_QUOTES)
    st.markdown(f"""
    <div style='margin-top:2rem; padding:12px; border-top:1px solid #30363d;
                font-size:0.68rem; color:#8b949e; font-style:italic; line-height:1.5;'>
      {quote}<br>
      <span style='color:#58a6ff; font-style:normal;'>{author}</span>
    </div>
    """, unsafe_allow_html=True)

# ── MAIN CONTENT ──────────────────────────────────────────────────────────────
# Header
st.markdown("""
<div style='margin-bottom: 2rem;'>
  <h1 style='font-size:1.8rem; margin-bottom:4px; color:#e6edf3;'>
    <span style='color:#39d353;'>EvoSub</span> <span style='color:#D43959;'> Pattern</span>  <span style='color:#39d353;'>Mining</span>
  </h1>
  <p style='color:#8b949e; font-size:0.88rem; font-family: DM Sans, sans-serif; max-width:650px;'>
    Annotate mass spectra using structural queries. Draw a molecule, paste SMILES, or load a list —
    then upload your spectral file to begin the pattern mining.
  </p>
</div>
""", unsafe_allow_html=True)

# ── Status cards ──────────────────────────────────────────────────────────────
col1, col2, col3 = st.columns(3)

with col1:
    n_struct = len(st.session_state.smiles_list)
    status_color = "#39d353" if n_struct > 0 else "#8b949e"
    status_badge = "READY" if n_struct > 0 else "EMPTY"
    badge_cls = "badge-green" if n_struct > 0 else "badge-red"
    st.markdown(f"""
    <div class="evo-card evo-card-accent">
      <div style='font-size:0.68rem; color:#8b949e; text-transform:uppercase; letter-spacing:2px;
                  font-family:Space Mono,monospace; margin-bottom:6px;'>STRUCTURES</div>
      <div style='font-size:2rem; font-family:Space Mono,monospace; color:{status_color}; font-weight:700;'>{n_struct}</div>
      <span class="badge {badge_cls}">{status_badge}</span>
    </div>
    """, unsafe_allow_html=True)

with col2:
    has_file = st.session_state.uploaded_spectra is not None
    f_color = "#39d353" if has_file else "#8b949e"
    f_badge = "LOADED" if has_file else "MISSING"
    f_cls = "badge-green" if has_file else "badge-red"
    f_name = st.session_state.uploaded_spectra.name if has_file else "—"
    st.markdown(f"""
    <div class="evo-card evo-card-blue">
      <div style='font-size:0.68rem; color:#8b949e; text-transform:uppercase; letter-spacing:2px;
                  font-family:Space Mono,monospace; margin-bottom:6px;'>SPECTRA FILE</div>
      <div style='font-size:0.85rem; font-family:Space Mono,monospace; color:{f_color}; font-weight:700;
                  word-break:break-all;'>{f_name[:22]}{'…' if len(f_name)>22 else ''}</div>
      <span class="badge {f_cls}">{f_badge}</span>
    </div>
    """, unsafe_allow_html=True)

with col3:
    run_status = "RUNNING" if st.session_state.run_clicked else "WAITING"
    r_color = "#f78166" if st.session_state.run_clicked else "#8b949e"
    r_cls = "badge-red" if st.session_state.run_clicked else "badge-blue"
    st.markdown(f"""
    <div class="evo-card">
      <div style='font-size:0.68rem; color:#8b949e; text-transform:uppercase; letter-spacing:2px;
                  font-family:Space Mono,monospace; margin-bottom:6px;'>ENGINE STATUS</div>
      <div style='font-size:2rem; font-family:Space Mono,monospace; color:{r_color}; font-weight:700;'>●</div>
      <span class="badge {r_cls}">{run_status}</span>
    </div>
    """, unsafe_allow_html=True)

# ── Main tabs ─────────────────────────────────────────────────────────────────
main_tab1, main_tab2, main_tab3 = st.tabs(["🔬 Results", "📁 Input Preview", "⚙️ Settings"])

with main_tab1:
    if not st.session_state.run_clicked:
        # Idle state with nice evolution graphic
        st.markdown("""
        <div style='text-align:center; padding:3rem 2rem; border:1px dashed #30363d;
                    border-radius:12px; margin-top:1rem;'>
          <div style='font-size:3.5rem; margin-bottom:1rem;'>🦕 → 🦎 → 🧬 → 🔬</div>
          <div style='font-family: Space Mono, monospace; font-size:1.1rem; color:#e6edf3; margin-bottom:8px;'>
            Evolution is waiting for your query.
          </div>
          <div style='font-size:0.85rem; color:#8b949e; max-width:500px; margin:0 auto; line-height:1.7;'>
            Load a structure in the sidebar, upload a spectral file,
            then click <strong style='color:#39d353;'>EVOLVE & ANNOTATE</strong>
            to begin. Results will appear here.
          </div>
          <div style='margin-top:2rem; font-size:0.7rem; color:#30363d; font-family:monospace;'>
            homo sapiens discovered mass spec ~80 years ago · microbes discovered metabolites ~3.8 billion years ago
          </div>
        </div>
        """, unsafe_allow_html=True)
    else:
        precision = st.session_state.precision
        prog_bar = st.progress(0, text="🧬 Initialising fragment evolution…")
    
        query_smiles = st.session_state.smiles_list

        n_motifs = st.session_state.n_motifs
        n_elites = 1
        best_motif_specs = []
        best_motifs = []

        loaded_specs = list(load_and_check_spectra(uploaded_file.name))
        matching_specs = loaded_specs
        len_loaded_specs = len(loaded_specs) 
        k = 0
        while (len_loaded_specs-len(loaded_specs)) != 1 and len(matching_specs)-(len_loaded_specs-len(loaded_specs))>5:
            k += 1
            if k == 5:
                break
            
            matching_specs, specs, fragment_space, smiles, matching_smiles = create_fragment_space(
                loaded_specs,
                query_smiles,
                input_type=st.session_state.input_type,
                max_weight=st.session_state.max_weight,
                min_weight=st.session_state.min_weight,
                matches_only=True
            )

            motifs = initialize_random_motifs(fragment_space, n_motifs=n_motifs, min_frags=2, max_frags=5)

            n_generations = st.session_state.n_generations

            for i, gen in enumerate(range(n_generations)):
                prog_bar.progress(int((i + 1) / n_generations * 100), text=f"I am evolving (run {k} generation: {gen})")
                
                fitnesses = fitness_function(
                    motifs, 
                    matching_smiles, 
                    smiles, 
                    specs,
                    st.session_state.tp_base,
                    st.session_state.fn_penalty,
                    st.session_state.mass_weight,
                    st.session_state.motif_weight
                )
                elites = get_elites(motifs, fitnesses, num_elites=2)
                
                next_gen_motifs = []
                while len(next_gen_motifs) < (n_motifs - n_elites):
                    p1 = roulette_wheel_selection(motifs, fitnesses)
                    p2 = roulette_wheel_selection(motifs, fitnesses)

                    child = one_point_crossover(p1, p2)
                    child = mutate(fragment_space, child, mutation_rate=0.2)

                    next_gen_motifs.append(child)
                
                next_gen_motifs.extend(elites)
                motifs = next_gen_motifs

            final_fitnesses = fitness_function(
                motifs, 
                matching_smiles, 
                smiles, 
                specs,
                st.session_state.tp_base,
                st.session_state.fn_penalty,
                st.session_state.mass_weight,
                st.session_state.motif_weight
            )

            best_index = max(range(len(motifs)), key=lambda i: final_fitnesses[i])

            best_motif = motifs[best_index]
            best_fit = final_fitnesses[best_index]
  
            
            best_motif_smiles = []
            for spec in matching_specs:
                if set(best_motif).issubset(spec.peaks.mz.round(precision)):
                  best_motif_specs.append(spec)
                  best_motifs.append(best_motif)
                  best_motif_smiles.append(spec.get("smiles"))

            spectra = []
            for spec in loaded_specs:
                smi = spec.get("smiles")
                if smi not in best_motif_smiles:
                    spectra.append(spec)
            
            loaded_specs = spectra
                
        
        st.success("✅ Fragmentation evolution reached its final.")
        #st.markdown("""
        #<div style='margin:1rem 0;'>
        #  <div style='font-family:Space Mono,monospace; font-size:0.8rem; color:#8b949e; margin-bottom:8px;'>
        #    // top hits — ranked by evolutionary fitness score
        #  </div>
        #</div>
        #""", unsafe_allow_html=True)
        
        for j, (spec, best_motif) in enumerate(zip(best_motif_specs, best_motifs)):
            
            counter_motifs = Counter(tuple([tuple(motif) for motif in best_motifs]))

            col_a, col_b, col_c, col_d, col_e = st.columns([2, 2, 1.5, 1, 4])
            with col_a:
                st.markdown(f"**{spec.get('smiles')}**")
                st.markdown(f"<span class='badge badge-blue'>Compound</span>", unsafe_allow_html=True)
            with col_b:
                st.code(query_smiles[0] + ("…" if len(query_smiles[0]) > 40 else ""), language=None)
                st.markdown(f"<span class='badge badge-blue'>Substructure</span>", unsafe_allow_html=True)
            with col_c:
                color = "#39d353" if counter_motifs[tuple(best_motif)]/len(matching_specs) >= 0.8 else "#58a6ff" if counter_motifs[tuple(best_motif)]/len(matching_specs) >= 0.5 else "#8b949e"
                st.markdown(f"<div style='font-family:Space Mono,monospace; font-size:1.1rem; color:{color}; font-weight:700;'>{round(100*(counter_motifs[tuple(best_motif)]/len(matching_specs)),2)}%</div>", unsafe_allow_html=True) #something wrong here!
                st.markdown(f"<div class='evo-progress'><div class='evo-progress-fill' style='width:{len(matching_specs)}%'></div></div>", unsafe_allow_html=True)
            with col_d:
                st.markdown(f"**{[float(k) for k in best_motif]}**")
            with col_e:
              mz_values = spec.peaks.mz.round(precision)
              intensities = spec.peaks.intensities        

              fig = go.Figure()
              for mz, intensity in zip(mz_values, intensities):
                  fig.add_trace(go.Scatter(
                      x=[mz-0.01, mz+0.01],
                      y=[0, intensity],
                      mode='lines',
                      line=dict(color='#58a6ff', width=2),
                      showlegend=False
                  ))

              idx = [i for i, mz in enumerate(mz_values) if mz in best_motif]
              for i in idx:
                  fig.add_trace(go.Scatter(
                      x=[mz_values[i]-0.01, mz_values[i]+0.01],
                      y=[0, intensities[i]],
                      mode='lines',
                      line=dict(color="#ff5858", width=2),
                      showlegend=False
                  )) 

              fig.update_xaxes(range=[0, max(mz_values)+10])

              fig.update_layout(
                  xaxis_title="m/z",
                  yaxis_title="Intensity",
                  plot_bgcolor='#0d1117',
                  paper_bgcolor='#0d1117',
                  font=dict(color='#8b949e'),
                  margin=dict(l=10, r=10, t=10, b=40),
                  height=200
              )
              st.plotly_chart(fig, use_container_width=True)

            st.markdown("---")

        st.session_state.run_clicked = False
        # Reset button
        if st.button("🔄 Reset & run again"):
            st.rerun()

with main_tab2:
    c1, c2 = st.columns(2)

    with c1:
        st.markdown('<div class="section-label">// matching structures</div>', unsafe_allow_html=True)
        if st.session_state.smiles_list and st.session_state.uploaded_spectra:
            loaded_specs = list(load_and_check_spectra(uploaded_file.name))
            query_smiles = st.session_state.smiles_list
            matching_specs, specs, fragment_space, smiles, matching_smiles = create_fragment_space(
                loaded_specs,
                query_smiles,
                input_type=st.session_state.input_type,
                max_weight=st.session_state.max_weight,
                min_weight=st.session_state.min_weight,
                matches_only=True
            )
            st.markdown(f"""
            <div class="evo-card evo-card-accent">
              <div style='font-size:0.75rem; color:#8b949e; margin-bottom:8px;'>
                {len(st.session_state.smiles_list)} structure(s) queued for annotation
              </div>
            """, unsafe_allow_html=True)
            for i, sm in enumerate(matching_smiles):
                st.markdown(f"`{i+1}.` `{sm}`")
            st.markdown("</div>", unsafe_allow_html=True)
        else: 
            st.markdown("""
            <div style='color:#8b949e; font-size:0.85rem; padding:1rem; border:1px dashed #30363d; border-radius:8px;'>
              No structures loaded yet. Use the sidebar to draw, paste, or import SMILES.
            </div>
            """, unsafe_allow_html=True)


    with c2:
        st.markdown('<div class="section-label">// spectra file preview</div>', unsafe_allow_html=True)
        if st.session_state.uploaded_spectra:
            content = st.session_state.uploaded_spectra.getvalue().decode("utf-8", errors="replace")
            lines = content.split("\n")
            preview = "\n".join(lines[:40])
            n_spectra = content.count("BEGIN IONS") or content.count("NAME:") or "?"
            st.markdown(f"""
            <div class="evo-card evo-card-blue">
              <div style='font-size:0.75rem; color:#8b949e; margin-bottom:8px;'>
                📄 {st.session_state.uploaded_spectra.name}
                &nbsp;·&nbsp; {len(lines)} lines
                &nbsp;·&nbsp; {len(st.session_state.uploaded_spectra.getvalue())/1024:.1f} KB
              </div>
            """, unsafe_allow_html=True)
            st.code(preview, language="text")
            st.markdown("</div>", unsafe_allow_html=True)
        else:
            st.markdown("""
            <div style='color:#8b949e; font-size:0.85rem; padding:1rem; border:1px dashed #30363d; border-radius:8px;'>
              No file uploaded yet. Upload an MGF or MSP file in the sidebar.
            </div>
            """, unsafe_allow_html=True)

with main_tab3:
    st.markdown('<div class="section-label"><span style="color:#D43959;"> // annotation parameters</span></div>', unsafe_allow_html=True)
    col1, col2 = st.columns(2)
    with col1:
        st.slider("number motifs", 0, 1000, 100, step=10, key="n_motifs")
        st.number_input("max mz", 100, 1000, 500, key="max_weight")
        st.number_input("precsion", 1, 4, 2, key="precision")
        st.markdown('</div>', unsafe_allow_html=True)
    with col2:
        st.slider("number generations", 0, 10000, 100, step=100, key="n_generations")
        st.number_input("min mz", 10, 100, 60, key="min_weight")
        st.checkbox("Allow neutral losses (not implemented yet)", value=False, key="neutral_losses")
        st.checkbox("Allow frag mass diffs (not implemented yet)", value=False, key="mass_differences")
        st.markdown('</div>', unsafe_allow_html=True)
    
    with st.container():
        st.markdown('<div class="section-label"><span style="color:#39d353;">// fitness function</span></div>', unsafe_allow_html=True)
        col1, col2 = st.columns(2)
        with col1:
            tp_base = st.slider("True Positive Base Reward (+)", 0, 10, 2, key="tp_base")
            motif_weight = st.slider("Motif Length Term Weight (+)", 0.0, 2.0, 1.0, 0.1, key="motif_weight")
        with col2:
            mass_weight = st.slider("Fragment Mass Sum Weight (+)", 0.0, 2.0, 0.0, 0.1, key="mass_weight")
            fn_penalty = st.slider("False Negative Penalty (-)", 0, 10, 1, key="fn_penalty")

        # --- Display the formula with current values ---
        st.markdown(f"""
            <div style='font-size:0.82rem; color:#8b949e; line-height:1.8; margin-top:-1rem;'>
              <code style='color:#58a6ff;'>f(tp) = Σ(tp) + {tp_base} + {motif_weight}*(len(motif)+1 / len(motif)) + {mass_weight}*Σ(mass+1/mass)</code><br>
              <code style='color:#58a6ff;'>f(fn) = Σ(fn) - {fn_penalty}</code>
            </div>
        """, unsafe_allow_html=True)
    
