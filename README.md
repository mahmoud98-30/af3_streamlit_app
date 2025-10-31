# 🧬 AlphaFold-3 RBD–ACE2 Deep Structural Analyzer

A **Streamlit web application** for exploring, analyzing, and visualizing protein–protein complexes predicted by **AlphaFold 3**, focused on studying the **SARS-CoV-2 Spike RBD – Human ACE2** interaction.  
The app integrates **3D visualization**, **interface mapping**, **physicochemical analytics**, and **sequence exploration** — all in one interactive dashboard.

---

## 🚀 Features Overview

| Module | Description |
|--------|-------------|
| **🧩 3D Viewer** | Upload AlphaFold `.cif` or `.pdb` file (e.g., RBD + ACE2) and view the structure interactively in 3D, colored by **pLDDT confidence**. |
| **🧬 Interface Analysis** | Compute all residue-level **contacts** between two protein chains, show **distance distribution**, and estimate **buried surface area (ΔSASA)**. |
| **📊 Structural Analytics** | Summarize **global protein metrics** (residues, atoms, chains, mean pLDDT) and **amino acid composition** (polar/hydrophobic/charged). |
| **🧫 Protein Sequences** | View built-in RBD (XBB.1.5) and ACE2 (Human) sequences, color-coded by amino-acid type with hover tooltips explaining chemical properties. |

---

## 🧠 Scientific Motivation

This project helps visualize and interpret **AlphaFold-3 multimer predictions** for complexes like the SARS-CoV-2 Spike RBD binding to ACE2.  
It supports:
- Analyzing the **binding interface strength** and contacts  
- Estimating **ΔSASA** (buried surface area at binding site)  
- Comparing **hydrophobic vs polar residue distribution**  
- Visualizing **confidence scores (pLDDT)** from AlphaFold  
- Understanding **sequence composition and mutational context**

---

## 🧩 Requirements

- **Python 3.9+**
- **Streamlit**
- **Biopython**
- **Py3Dmol**
- **Matplotlib**
- **Pandas**
- **NumPy**

Install dependencies:

```bash
pip install streamlit biopython py3Dmol matplotlib pandas numpy
```

---

## ⚙️ Running the App

```bash
streamlit run app.py
```

Open your browser at **http://localhost:8501**

---

## 📂 File Inputs

| File Type | Required | Description |
|------------|-----------|--------------|
| `.cif` or `.pdb` | ✅ Yes | AlphaFold 3 model of RBD–ACE2 complex. |
| (Optional) `.json` | ❌ No | Confidence summary (if available). |

---

## 🧭 Dashboard Workflow

### 1️⃣ 3D Viewer
- Upload your **AlphaFold complex file**.  
- The structure appears interactively.  
- Chains are automatically detected (A = RBD, B = ACE2).  
- Color scale represents **pLDDT confidence**.

### 2️⃣ Interface Analysis
- Choose **Viral Chain (RBD)** and **Host Chain (ACE2)**.  
- Set the **distance cutoff** (default = 4.0 Å).  
- Click **Analyze Interface** to:
  - Compute all RBD↔ACE2 residue contacts  
  - Display total contact count and ΔSASA  
  - Plot a **histogram** of interatomic distances

### 3️⃣ Structural Analytics
- Calculates overall model statistics:
  - Total residues, atoms, chains, mean pLDDT  
- Shows **composition table** of each chain:
  - % Polar, % Hydrophobic, % Charged residues  
- Includes a comparative bar chart for quick visual analysis.

### 4️⃣ Protein Sequences
- Displays the **RBD (XBB.1.5)** and **ACE2 (Human)** sequences directly in the app.  
- Amino acids are color-coded:
  - 🟡 Hydrophobic  
  - 🔵 Polar  
  - 🟢 Positively charged  
  - 🔴 Negatively charged  
  - 🟣 Special (Gly, Pro)  
- Hover over residues for chemical group information.

---

## 🧮 Outputs and Interpretation

| Metric | Meaning |
|--------|----------|
| **ΔSASA (Å²)** | Approximate buried surface area at the binding interface; higher → stronger binding. |
| **# of Contacts** | Total residue pairs ≤ cutoff distance (e.g., 4 Å). |
| **Mean pLDDT** | Average model confidence; high (>90) → highly reliable regions. |
| **Composition Table** | Shows polarity and charge distribution per chain, useful for stability analysis. |

---

## 🌐 Built-in Data

The app comes preloaded with:
- **RBD_XBB15 sequence** (Omicron XBB.1.5 variant)  
- **ACE2_Human sequence** (UniProt Q9BYF1 fragment)  

These can be replaced or expanded in `SEQUENCES` inside `app.py`.

---

## 🧩 Example Use Case

1. Generate AlphaFold 3 prediction of RBD + ACE2 complex.  
2. Download the `.cif` result file (e.g., `fold_2025_10_31_15_08_model_0.cif`).  
3. Upload it into the Streamlit dashboard.  
4. View:
   - 3D structure + interface map  
   - Residue composition of each chain  
   - Distance histogram  
   - Color-coded sequences  

This lets you **compare variants (e.g., Wuhan vs XBB.1.5)** or inspect **binding site alterations** caused by mutations.

---

## 📘 Citation and Credits

- **AlphaFold 3**: DeepMind, 2024.  
- **Py3Dmol**: 3D molecular viewer for the web.  
- **Biopython**: Structural bioinformatics toolkit.  

Developed by **Mahmoud Al-Forawi**  
Dresden, Germany 🇩🇪  
(Backend Engineer & AI/Bioinformatics Researcher)

---

## 🧭 Future Enhancements
- 🧫 Mutation map highlighting RBD mutations (e.g., N501Y, E484A).  
- ⚡ Electrostatic and H-bond mapping via residue charge detection.  
- 🔬 Comparison mode for multiple AlphaFold models.  
