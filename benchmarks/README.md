# ChiralFold Benchmarks

This directory contains the benchmark scripts used to generate the
quantitative results reported in the paper and the README. Every numeric
claim — violation rates, error counts, MolProbity correlations, the
PDB-wide D-residue survey — is reproducible from the scripts below.

## Scripts

| Script | Purpose | Output(s) |
|--------|---------|-----------|
| `archive_chirality/survey_d_residues.py` | **D-residue survey.** Hand of every D-amino-acid residue in the 1 January 2026 PDB snapshot, from native mmCIF, next to the wwPDB flag. numpy + gemmi, no ChiralFold. | `results/d_residue_verification.csv`, `…_summary.json`, `results/ccd_code_coverage_summary.csv` |
| `reproduce_d_residue_errors.py` | Offline recomputation of that survey from the stored coordinates (numpy only). | console output |
| `archive_chirality/trace_labels.py` | Name of each D residue in its first archived copy: which labels came from later archive clean-ups. | `results/archive_chirality/d_label_history*` |
| `archive_chirality/classify_mismatches.py` | Counts the curated origin table and checks it covers the survey. | `results/error_classification.json` |
| `archive_chirality/scan_reports.py` | Streams every wwPDB validation report of one snapshot and keeps the chirality flags. | `results/archive_chirality/{entries,flags}_*.csv.gz` |
| `archive_chirality/entry_details.py` | Method, processing site and release date of each entry (RCSB Data API). | `results/archive_chirality/entry_details_*.csv.gz` |
| `archive_chirality/summarise_archive.py` | Flag counts by class and deposition year, and by method and processing site. | `results/archive_chirality/flags_by_year_*`, `wrong_hand_by_year_method_*`, `archive_summary_*` |
| `build_ccd_chirality_table.py` | Rebuilds the table of the hand each chemical component should have at its Cα (network, ~35 s). | `chiralfold/data/ccd_chirality.json` |
| `archive_chirality/atom_name_swaps.py` | Tests whether wrong-hand L residues only have exchanged atom names. | `results/archive_chirality/wrong_hand_atom_names_*` |
| `archive_chirality/chiralfold_vs_wwpdb.py` | Runs the ChiralFold auditor on sampled entries and compares it with the wwPDB flags, residue by residue. | `results/archive_chirality/chiralfold_vs_wwpdb.json` |
| `archive_chirality/analyse_fate.py` | Follows each flagged Cα from one snapshot to a later one. | `results/archive_chirality/fate_*` |
| `experimental_structure_validation.py` | Checks each mismatch against the CCD's own coordinates and the wwPDB flag. | `results/experimental_validation_report.json` |
| `af3_correction_geometry.py` | What the AF3 correction does to nearby bond angles. | `results/af3_correction_geometry.json` |
| `d_residue_survey.py` | Superseded first survey (legacy `.pdb` files); replaced by `archive_chirality/survey_d_residues.py`. | – |
| `childs2025_comparison.py` | Reproduces the 41-sequence ChiralFold vs AlphaFold 3 comparison on the Childs et al. (2025) datasets (DP19/DP9/DP12 + variants). | `results/childs2025_comparison.json` |
| `molprobity_comparison.py` | Benchmarks ChiralFold's auditor against wwPDB/MolProbity validation reports on 31 reference structures (X-ray, NMR, cryo-EM). Reports the canonical Spearman ρ = 0.49, p = 0.006. | `results/molprobity_comparison.json`, `results/molprobity_comparison.png` |
| `bulletproof_verification.py` | Superseded checks of the first survey; needs local files that are not in the repository. | – |
| `mirror_binder_design.py` | Mirror-image L→D pipeline applied to the p53:MDM2 complex (PDB 1YCR / 3IWY), producing a D-peptide binder candidate retaining the Phe/Trp/Leu hotspot. | `results/3IWY_D_mirror.pdb`, `results/mirror_binder_design.png` |
| `mirror_pipeline_benchmark.py` | L↔D round-trip validation on 5 reference proteins (13,767 atoms total, 0.0 Å coordinate error). | `results/mirror_pipeline_benchmark.png` |
| `folding_quality_benchmark.py` | Conformer-ensemble folding quality (planarity, Ramachandran) on the Childs DP12:MDM2 system. | `results/folding_quality.png` |
| `survey_and_docking_figures.py` | Generates publication-ready figures combining survey statistics and docking scores. | `results/survey_and_docking.png` |
| `pdb_50_set.py` | Downloads the 50-structure reference set used for the MolProbity comparison. | `results/pdb50/` |
| `run_full_benchmark.py` | End-to-end pipeline: runs the chirality benchmark across all 46 sequences (`PURE_D_SEQS` + `DIASTEREOMER_SEQS`) and writes the headline summary. | `results/summary.json`, `results/benchmark_results.png` |
| `test_v22_improvements.py` | Smoke test for the v3.2 planarity-fix and validator improvements. | console output |
| `v3_comprehensive_benchmark.py` | All-in-one v3 benchmark used to verify the full release. | console summary |

## Reproducibility

All steps below run in minutes. Only `archive_chirality/scan_reports.py` is slow, and its
output is in the repository.

To reproduce from a clean checkout:

```bash
pip install -e ".[dev]"

# 1. Headline ChiralFold vs AF3 benchmark (fast, < 1 min)
python benchmarks/childs2025_comparison.py

# 2. MolProbity comparison (downloads 31 PDBs the first time, ~5 min)
python benchmarks/molprobity_comparison.py

# 3. D-residue survey (network, 1-2 min) and its offline recomputation
pip install gemmi
python benchmarks/archive_chirality/survey_d_residues.py
python benchmarks/reproduce_d_residue_errors.py

# 4. Origin of the wrong labels (network, ~30 s)
python benchmarks/archive_chirality/trace_labels.py
python benchmarks/archive_chirality/classify_mismatches.py

# 5. Fate of flagged errors, from the stored scan tables (network, ~1 min)
python benchmarks/archive_chirality/analyse_fate.py --tables results/archive_chirality \
    --baseline 20141203 --latest 20260101 --out results/archive_chirality

# 6. Cross-check with the CCD and the wwPDB reports (network, < 30 s)
python benchmarks/experimental_structure_validation.py

# 7. Full benchmark suite (regenerates summary.json + figures)
python benchmarks/run_full_benchmark.py
```

`survey_d_residues.py` loads no ChiralFold code, so the counts can be confirmed without
trusting the package.

## Expected runtimes (rough)

| Step | Time | Notes |
|------|------|-------|
| `childs2025_comparison.py` | 30 s | RDKit-only |
| `molprobity_comparison.py` | 3–5 min | first run downloads 31 PDBs |
| `archive_chirality/survey_d_residues.py` | 1–2 min | network |
| `archive_chirality/scan_reports.py` | 10–40 min per snapshot | streams 3–15 GB |
| `archive_chirality/analyse_fate.py` | ~1 min | network |
| `run_full_benchmark.py` | 2–4 min | invokes 46-sequence suite |
