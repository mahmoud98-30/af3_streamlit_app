import streamlit as st
import py3Dmol, tempfile, os, numpy as np, pandas as pd, matplotlib.pyplot as plt
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, Selection, NeighborSearch, SASA
from collections import Counter

# ============================================================
# --------------- Built-in sequences
# ============================================================

SEQUENCES = [
    {
        "protein_name": "RBD_XBB15",
        "sequence": "RVQPTESIVRFPNITNLCPFGEVFNATRFASVYAWNRKRISNCVADYSVLYNSASFSTFKCYGVSPTKLNDLCFTNVYADSFVIRGDEVRQIAPGQTGKIADYNYKLPDDFTGCVIAWNSNNLDSKVGGNYNYLYRLFRKSNLKPFERDISTEIYQAGSTPCNGVEGFNCYFPLQSYGFQPTNGVGYQPYRVVVLSFELLHAPATVCGPKKSTNLVKNKCVNFNFNGLTGTGVLTESNKKFLPFQQFGRDIADTTDAVRDPQTLEILDITPCSFGGVSVITPGTNTSNQVAVLYQDVNCTEVPVAIHADQLTPTWRVYSTGSNVFQTRAGCLIGAEHVNNSYECDIPIGAGICASYQTQTNSPRRAR"
    },
    {
        "protein_name": "ACE2_Human",
        "sequence": "MSSSSWLLLSLVAVTAAQSTIEEQAKTFLDKFNHEAEDLFYQSSLASWNYNTNITEENVQNMNNAGDKWSAFLKEQSTQDTELVIKYEGSTVQLNRTLFNTMSTYEDKQNKPCYPLNYSLNDKPWGRNHIDAAKSFLNMESLPGFDFQGTLVKPNELQNVTENFNQTVEKDSYGGDFTWTLVDKSEIHINLNLSNDPGLYACANVDTWDSKDQFWEAWLHEAGHGDFRILMCTKVTMDDFLTAHHEMGHIQYDMAYAAQPFLLRNGANEGFHEAVGEIMSLSYKDSTLTSHLTKKQLQALNTLTQGDLQNIASVWNSTKNSNQCVNPF"
    }
]

# ============================================================
# --------------- Helper functions
# ============================================================

def load_structure(uploaded_file):
    suffix = uploaded_file.name.lower().split(".")[-1]
    with tempfile.NamedTemporaryFile(delete=False, suffix=f".{suffix}") as tmp:
        tmp.write(uploaded_file.getvalue())
        path = tmp.name
    parser = MMCIFParser(QUIET=True) if suffix == "cif" else PDBParser(QUIET=True)
    structure = parser.get_structure("model", path)
    io = PDBIO(); io.set_structure(structure)
    tmp_pdb = tempfile.NamedTemporaryFile(delete=False, suffix=".pdb")
    io.save(tmp_pdb.name); tmp_pdb.seek(0)
    pdb_bytes = tmp_pdb.read()
    return structure, pdb_bytes


def list_chains(structure):
    return sorted(set(c.id for m in structure for c in m))


def compute_contacts(structure, chainA, chainB, cutoff=4.0):
    all_atoms = Selection.unfold_entities(structure, "A")
    ns = NeighborSearch(all_atoms)
    atomsA = [a for a in all_atoms if a.get_parent().get_parent().id == chainA]
    rows = []
    for a in atomsA:
        for b in ns.search(a.coord, cutoff, "A"):
            if b.get_parent().get_parent().id == chainB:
                ra, rb = a.get_parent(), b.get_parent()
                rows.append({
                    "A.res": f"{chainA}:{ra.get_resname()} {ra.get_id()[1]}",
                    "B.res": f"{chainB}:{rb.get_resname()} {rb.get_id()[1]}",
                    "dist(Å)": round(np.linalg.norm(a.coord - b.coord), 2)
                })
    df = pd.DataFrame(rows).drop_duplicates(subset=["A.res","B.res"])
    return df.sort_values("dist(Å)")


def calc_buried_sasa(structure, chainA, chainB):
    sr = SASA.ShrakeRupley(); sr.compute(structure, level="C")
    total = sum(a.sasa for a in structure.get_atoms())
    model = next(structure.get_models())
    a_atoms = list(model[chainA].get_atoms())
    b_atoms = list(model[chainB].get_atoms())
    tmp = SASA.ShrakeRupley()
    tmp.compute(model[chainA]); sasaA = sum(a.sasa for a in a_atoms)
    tmp.compute(model[chainB]); sasaB = sum(a.sasa for a in b_atoms)
    return round((sasaA + sasaB) - total, 2)


def residue_composition(structure, chain_id):
    polar = {"SER","THR","ASN","GLN","TYR","CYS"}
    hydrophobic = {"ALA","VAL","ILE","LEU","MET","PHE","TRP","PRO"}
    charged = {"ASP","GLU","LYS","ARG","HIS"}
    counts = Counter({"polar":0,"hydrophobic":0,"charged":0})
    total = 0
    for m in structure:
        for c in m:
            if c.id == chain_id:
                for r in c:
                    total += 1; name = r.get_resname()
                    if name in polar: counts["polar"] += 1
                    elif name in hydrophobic: counts["hydrophobic"] += 1
                    elif name in charged: counts["charged"] += 1
    for k in counts: counts[k] = round(counts[k] / max(total,1) * 100, 2)
    return counts


def show_3d(pdb_bytes):
    pdb_str = pdb_bytes.decode("utf-8", errors="ignore")
    view = py3Dmol.view(width=850, height=520)
    view.addModel(pdb_str, "pdb")
    view.setStyle({"cartoon": {"colorscheme": "Bfactor"}})
    view.zoomTo()
    st.components.v1.html(view._make_html(), height=520)


def render_sequence(seq_data):
    color_map = {
        "hydrophobic": "#FFD54F",
        "polar": "#4FC3F7",
        "charged_positive": "#81C784",
        "charged_negative": "#E57373",
        "special": "#BA68C8",
    }
    aa_groups = {
        "hydrophobic": "AILMFWVY",
        "polar": "STNQC",
        "charged_positive": "KRH",
        "charged_negative": "DE",
        "special": "GP"
    }
    def aa_type(aa):
        for t, letters in aa_groups.items():
            if aa in letters: return t
        return "other"
    html = "<div style='font-family:monospace; line-height:1.8;'>"
    for i, aa in enumerate(seq_data):
        t = aa_type(aa); color = color_map.get(t, "#E0E0E0")
        tooltip = f"Amino acid: {aa}<br>Group: {t.replace('_',' ')}"
        html += f"<span title='{tooltip}' style='background-color:{color}; padding:2px; border-radius:3px;'>{aa}</span>"
        if (i+1)%50==0: html += "<br>"
    html += "</div>"
    return html

# ============================================================
# -------------------- Streamlit UI
# ============================================================

st.set_page_config(page_title="AlphaFold-3 RBD–ACE2 Dashboard", layout="wide")
st.title("🧬 AlphaFold-3 RBD–ACE2 Deep Structural Analyzer")

st.sidebar.header("Upload your AlphaFold model (.cif or .pdb)")
file_complex = st.sidebar.file_uploader("Upload complex model", type=["cif","pdb"])

tab1, tab2, tab3, tab4 = st.tabs([
    "3D Viewer",
    "Interface Analysis",
    "Structural Analytics",
    "Protein Sequences"
])

# ------------- TAB 1: 3D Viewer
with tab1:
    st.subheader("Complex 3D Structure (colored by pLDDT)")
    if file_complex:
        structure, pdb_bytes = load_structure(file_complex)
        show_3d(pdb_bytes)
        st.success("✅ Structure loaded successfully.")
        st.caption("Chain A = Spike RBD, Chain B = ACE2 (Human). Rotate and zoom freely.")
    else:
        st.info("Upload your AlphaFold 3 model (.cif or .pdb).")

# ------------- TAB 2: Interface Analysis
with tab2:
    if file_complex:
        structure, _ = load_structure(file_complex)
        chains = list_chains(structure)
        if len(chains) >= 2:
            c1, c2 = st.columns(2)
            chainA = c1.selectbox("Viral chain (RBD)", chains, 0)
            chainB = c2.selectbox("Host chain (ACE2)", chains, 1)
            cutoff = st.slider("Contact distance cutoff (Å)", 3.0, 6.0, 4.0, 0.1)
            if st.button("Analyze Interface"):
                df = compute_contacts(structure, chainA, chainB, cutoff)
                st.write(f"**{len(df)} contacts found (≤ {cutoff} Å).**")
                st.dataframe(df)
                try:
                    delta_sasa = calc_buried_sasa(structure, chainA, chainB)
                    st.success(f"Estimated buried surface area ΔSASA ≈ {delta_sasa} Å²")
                except Exception as e:
                    st.warning(f"ΔSASA not available ({e})")
                if not df.empty:
                    fig, ax = plt.subplots()
                    ax.hist(df["dist(Å)"], bins=20, color="skyblue")
                    ax.set_xlabel("Distance (Å)")
                    ax.set_ylabel("Frequency")
                    ax.set_title("Distribution of Contact Distances")
                    st.pyplot(fig)
        else:
            st.warning("Less than two chains detected – need RBD + ACE2.")
    else:
        st.info("Upload a model to analyze contacts.")

# ------------- TAB 3: Structural Analytics
with tab3:
    if file_complex:
        structure, _ = load_structure(file_complex)
        st.subheader("📊 Global Structural Statistics")
        num_residues = sum(1 for _ in structure.get_residues())
        num_atoms = sum(1 for _ in structure.get_atoms())
        num_chains = len(list_chains(structure))
        mean_bfactor = np.mean([a.bfactor for a in structure.get_atoms()])
        c1,c2,c3,c4 = st.columns(4)
        c1.metric("Residues", num_residues)
        c2.metric("Atoms", num_atoms)
        c3.metric("Chains", num_chains)
        c4.metric("Mean pLDDT", f"{mean_bfactor:.2f}")

        st.markdown("---")
        st.subheader("⚗️ Chain Composition")
        rows=[]
        for ch in list_chains(structure):
            comp=residue_composition(structure,ch); comp["Chain"]=ch; rows.append(comp)
        df=pd.DataFrame(rows).set_index("Chain")
        st.dataframe(df.style.background_gradient(cmap="Blues"))
        st.bar_chart(df)
    else:
        st.info("Upload your complex model to generate analytics.")

# ------------- TAB 4: Protein Sequences
with tab4:
    st.subheader("🧬 Protein Sequences (RBD + ACE2)")
    for seq in SEQUENCES:
        name = seq["protein_name"]; sequence = seq["sequence"]
        st.markdown(f"### 🧫 {name}")
        st.caption(f"Length: {len(sequence)} amino acids")
        st.components.v1.html(render_sequence(sequence), height=200 + len(sequence)//2, scrolling=True)
