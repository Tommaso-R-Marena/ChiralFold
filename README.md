# ChiralFold

**Chirality-correct protein stereochemistry toolkit** — audit any PDB/mmCIF, fix AF3 chirality errors, build D-peptides by construction, and generate exact L↔D mirrors.

![Tests](https://github.com/Tommaso-R-Marena/ChiralFold/actions/workflows/ci.yml/badge.svg?branch=master)
[![PyPI](https://img.shields.io/pypi/v/chiralfold.svg)](https://pypi.org/project/chiralfold/)
[![Hugging Face Space](https://img.shields.io/badge/%F0%9F%A4%97%20Space-Launch%20Web%20UI-0D9488?style=for-the-badge)](https://huggingface.co/spaces/The-Philosopher/ChiralFold-App)
[![Reproduce D-residue errors (5 min)](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Tommaso-R-Marena/ChiralFold/blob/master/demos/Reproduce_PDB_D_Residue_Errors_5min.ipynb)

---

## Start here

| Goal | Link |
|------|------|
| **Use in a browser** | [Hugging Face Space](https://huggingface.co/spaces/The-Philosopher/ChiralFold-App) (in-app **Light / Dark** toggle) |
| **Reproduce D-residue survey errors (&lt;5 min)** | [Colab](https://colab.research.google.com/github/Tommaso-R-Marena/ChiralFold/blob/master/demos/Reproduce_PDB_D_Residue_Errors_5min.ipynb) · `python benchmarks/reproduce_d_residue_errors.py` |
| **Full mmCIF survey** (known errors + live mmCIF-only universe) | [Colab](https://colab.research.google.com/github/Tommaso-R-Marena/ChiralFold/blob/master/demos/Reproduce_mmCIF_D_Residue_Survey.ipynb) |
| **Interactive results dashboard** | [Colab dashboard](https://colab.research.google.com/github/Tommaso-R-Marena/ChiralFold/blob/master/demos/ChiralFold_Results_Dashboard.ipynb) |
| **Unusual cases + clash-safety** | [Colab](https://colab.research.google.com/github/Tommaso-R-Marena/ChiralFold/blob/master/demos/Demo_Unusual_Cases_Clash_Safety.ipynb) |
| **Web UI (audit / correct / mirror)** | [Hugging Face Space](https://huggingface.co/spaces/The-Philosopher/ChiralFold-App) |

Full reviewer path: [`docs/REVIEWER_COLAB.md`](docs/REVIEWER_COLAB.md).
| **Lean 4 chirality no-go proofs** | [`formal/chirality_nogo/`](formal/chirality_nogo/) |

---

## Install

Works on **Linux, macOS, and Windows** (Python 3.9–3.12).

### pip (recommended)

```bash
pip install -U pip
pip install "chiralfold==3.6.0"
python -c "import chiralfold; print(chiralfold.__version__)"
chiralfold --help
```

### Editable / from Git

```bash
git clone https://github.com/Tommaso-R-Marena/ChiralFold.git
cd ChiralFold
pip install -e .
pip install -e ".[dev]"    # pytest, ruff
pip install -e ".[web]"    # Gradio UI
pip install -e ".[viz]"    # matplotlib/seaborn
```

### conda (RDKit-friendly)

```bash
conda env create -f environment.yml   # or: conda install -c conda-forge rdkit
conda activate chiralfold             # if using environment.yml
pip install "chiralfold==3.6.0"
```

Conda package recipe: [`conda-recipe/`](conda-recipe/).

### Docker

```bash
docker pull ghcr.io/tommaso-r-marena/chiralfold:3.6.0
docker compose up web    # Gradio on http://localhost:7860
# or
docker run --rm -p 7860:7860 ghcr.io/tommaso-r-marena/chiralfold:3.6.0
```

Dockerfiles: `Dockerfile` (CLI/library), `Dockerfile.web` (Gradio).

### Hugging Face Space

Live UI: [The-Philosopher/ChiralFold-App](https://huggingface.co/spaces/The-Philosopher/ChiralFold-App).  
Use the in-app **Light / Dark** toggle (or `?__theme=light` / `?__theme=dark`) — both modes are contrast-checked.  
Source: [`hf_space/`](hf_space/). Local Gradio: `pip install "chiralfold[web]" && chiralfold-web`.

### Colab

Open any notebook under [`demos/`](demos/). Most auto-install `chiralfold==3.6.0` or gemmi/numpy for survey scripts.

Platform notes: [`docs/INSTALL.md`](docs/INSTALL.md) · PyPI publishing: [`docs/PYPI_PUBLISHING.md`](docs/PYPI_PUBLISHING.md).

---

## Reviewer path (&lt;5 minutes, offline)

Recompute the **28 D-label / L-coordinate mismatches** from the stored survey coordinates — no network beyond clone, numpy only:

```bash
git clone --depth 1 https://github.com/Tommaso-R-Marena/ChiralFold.git
cd ChiralFold
pip install numpy
python benchmarks/reproduce_d_residue_errors.py
```

Expected: `13,277` checkable residues · `28` mismatches · `15` structures · rate `0.21%`.

---

## What ChiralFold does

```python
from chiralfold import audit_pdb, correct_af3_output, mirror_pdb, ChiralFold
from chiralfold import fetch_structure, resolve_to_pdb

report = audit_pdb("protein.pdb")          # chirality, Rama, clashes, score
correct_af3_output("af3.pdb", "fixed.pdb") # fix inverted stereocenters
mirror_pdb("1YCR.pdb", "1YCR_D.pdb")       # exact L↔D (RMSD 0.0 Å)
pred = ChiralFold().predict("AFWKELDR")     # D-peptide, 0% violations by construction

# Optional (needs network): RCSB PDB ID or AlphaFold DB / UniProt
pdb = fetch_structure("1UBQ").path         # RCSB
af = fetch_structure("P04637").path        # AlphaFold DB
cif_as_pdb = resolve_to_pdb("model.cif")   # mmCIF → PDB
```

CLI (same fetchers): `chiralfold fetch P04637`, `chiralfold audit --id 1UBQ`,
`chiralfold correct-af3 --id AF-P01308-F1`. Uploads accept **PDB / mmCIF / FASTA**
(FASTA with a UniProt header → AFDB).

---

## Key results

| Result | Number | Artefact |
|--------|--------|----------|
| D-residue survey, whole PDB (1 Jan 2026) | **13,277** residues in **1,261** entries · **28** with L coordinates in **15** entries (0.21%) | `results/d_residue_verification_summary.json` |
| Already flagged by wwPDB validation reports | **28/28** | `results/d_residue_verification.csv` |
| Which side is wrong? | label **18** residues / 9 entries · coordinates **4** / 4 · unresolved **6** / 2 | `results/archive_chirality/mismatch_origins.csv` |
| D labels added by later archive clean-ups | **141** of 2,002 traceable residues; 6 of the 15 mismatched entries | `results/archive_chirality/d_label_history_summary.json` |
| New X-ray entries with a wrong-hand L residue | **0.63%** (deposited 2006–2009) → **0.04%** (2010–2013) | `results/archive_chirality/archive_summary_20260101.json` |
| Flagged centres corrected, Dec 2014 → Jan 2026 | **3** of **576** | `results/archive_chirality/fate_20141203_20260101_wrong_hand.json` |
| ChiralFold vs wwPDB chirality flags, 312 entries | **333/339** found · **0** extra | `results/archive_chirality/chiralfold_vs_wwpdb.json` |
| Ramachandran vs wwPDB (paper) | **n=362** · Spearman **ρ=0.52** · Pearson **r=0.853** | `results/ramachandran_279struct_chainfix_summary.json` |
| AF3 synthetic correction | **100%** detection · **0%** residual · ~38 ms | `results/af3_resource_benchmark.json` |
| Mirror clashscore | **Unchanged** (isometry) | `tests/test_clash_preservation.py` |
| Lean 4 chirality no-go | Distance-only reps cannot recover signed orientation (no `sorry`) | [`formal/chirality_nogo/`](formal/chirality_nogo/) |
| Auditor throughput (v3.6.0) | **3.5–3.9×** faster · ~18 µs/atom · linear to 25k atoms | `results/performance_benchmark.json` |
| Interface scoring (v3.6.0) | **3.1–6.1×** faster · peak RSS 1,260 → 183 MB | `results/performance_comparison.json` |

### Performance and correctness (v3.6.0)

`audit_pdb` is 3.5–3.9× faster and scales linearly (≈18 µs/atom up to 25k atoms);
`score_interface` is 3.1–6.1× faster and no longer allocates a dense
receptor × ligand distance matrix (two 8k-atom chains: 1,349 MB → 192 MB).
Reproduce both offline:

```bash
python benchmarks/performance_benchmark.py               # scaling + throughput
python benchmarks/compare_baseline_performance.py --baseline v3.5.1   # before/after
```

v3.6.0 also fixes several correctness defects — a C-terminal glycine built one
residue too many, an inverted chi1 sign convention (3IWY chi1 outliers 55.7% →
5.4%), missing D-residue rotamer wells, a pseudo-Cβ fallback that produced false
D-residue violations, insertion-code collisions, NMR-model flattening in
`mirror_pdb`, and Cα-based salt-bridge detection. Full list and measured effects:
[`CHANGELOG.md`](CHANGELOG.md). The PDB-wide survey numbers are unaffected — that
result comes from a numpy-only script that imports no ChiralFold code and was
re-verified (`python benchmarks/reproduce_d_residue_errors.py` → PASS).

MolProbity does **not** flag the D-residue annotation errors (L-only Cα check).

### Why “~245” became a full live survey of ~79

The historical “~245 mmCIF-only” figure counted failed legacy-`.pdb` downloads against a broad DPN/DAS/DAL CCD enumeration. Colab **can** handle a full mmCIF pass. We now discover the **live** mmCIF-only set by RCSB polymer+ligand CCD search + HEAD filter for missing `.pdb` (**79** entries at freeze; all scanned). That closes the format gap for known errors **and** the checkable mmCIF-only universe (`demos/Reproduce_mmCIF_D_Residue_Survey.ipynb`).

### Lean 4 formal proofs

Machine-checked theorems in [`formal/chirality_nogo/`](formal/chirality_nogo/) (Aristotle / Harmonic): reflection preserves pairwise distances but negates oriented volume; any readout factoring only through the distance matrix cannot determine chirality sign. Build with Lake (see that folder’s README). Methods snippet: `formal/chirality_nogo/paper_methods_snippet.tex`.

---

## Unusual cases

| Case | Example | What happens |
|------|---------|--------------|
| Strained / cyclic macrocycle | **1XT7** · **2RMI** | Signed volume still classifies Cα |
| Non-standard ligands (CCD) | **1OF6** · **1BG0** | Coordinates match L; CCD InChI confirms mislabel |
| Ultra-high resolution | **1HHZ** (0.99 Å) | Labeling failure, not density artifact |
| mmCIF-only (new) | **9BC4** DLE | Universe survey; V=+2.82 Å³ |
| Low-res / non-protein Rama | **5M2K** vancomycin | Excluded from protein Rama benchmark by pre-specified rule |

Mirror L↔D is a global isometry → clashscore identical. AF3 correction reflects Cβ and Hα across the N–Cα–C plane and moves the side chain with them, so the backbone is left exactly as it was; residual chirality violations go to **0%**.

---

## Repository map

```
chiralfold/          # Installable Python package
web/                 # Gradio UI (chiralfold-web)
hf_space/            # Hugging Face Space source
demos/               # Colab notebooks
benchmarks/          # Survey / validation / Rama scripts
results/             # Frozen CSV/JSON artefacts (not hand-edited)
formal/chirality_nogo/  # Lean 4 no-go proofs
tests/               # pytest suite
paper/submission/    # Bioinformatics Overleaf package
Overleaf/            # Zipped submission bundle
docs/                # Install + publishing notes
conda-recipe/        # conda-build recipe
Dockerfile*          # CLI and web images
```

Large coordinate caches (`results/mmcif_cache/`, local `d_survey/` downloads) are gitignored; frozen verification CSVs are the source of truth.

---

## Citation

```bibtex
@software{chiralfold2026,
  author = {Marena, Tommaso R.},
  title  = {ChiralFold: Chirality-correct protein stereochemistry toolkit},
  year   = {2026},
  url    = {https://github.com/Tommaso-R-Marena/ChiralFold}
}
```

AF3 D-peptide context: Childs, Zhou & Donald (2025) bioRxiv [10.1101/2025.03.14.643307](https://doi.org/10.1101/2025.03.14.643307).

---

## License

MIT — see [`LICENSE`](LICENSE).
