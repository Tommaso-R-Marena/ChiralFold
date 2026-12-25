# ChiralFold — Results Directory

This directory contains the data artefacts produced by the benchmark
scripts in `benchmarks/`. Numeric files (`*.csv`, `*.json`) are
canonical, frozen outputs and should not be edited manually. PDB files
included here are intentional reference structures used by the mirror
pipeline and auditor benchmarks.

## D-amino acid chirality verification

`d_residue_verification.csv` — 13,279 rows, one per D-amino-acid residue in the
1 January 2026 snapshot of the PDB (first model, one conformer per residue). Columns:

| Column | Description |
|--------|-------------|
| `pdb_id`, `deposited`, `released`, `method`, `resolution` | Entry details |
| `chain`, `resnum`, `icode`, `resname` | Residue, in author numbering |
| `in_polymer` | Part of a polymer chain (otherwise a ligand) |
| `altloc`, `occupancy` | Conformer used: the one with the highest summed occupancy |
| `has_all_atoms` | Whether N, CA, C, CB are all present |
| `signed_volume` | Å³; negative = D, positive = L |
| `chirality` | `D`, `L`, `planar` (below 1 Å³ either way) or `incomplete` |
| `is_error` | True if labelled D but the coordinates are L |
| `wwpdb_ca_flag` | Flag at this Cα in the wwPDB validation report, if any |
| `n_xyz` / `ca_xyz` / `c_xyz` / `cb_xyz` | Coordinates used |

```
signed_volume = dot(N − CA, cross(C − CA, CB − CA))
```

`d_residue_verification_summary.json` — 13,277 checkable residues; 13,233 D, 16 too flat,
**28 L in 15 entries** (0.21%). All 28 carry a wwPDB WRONG HAND flag.

`ccd_code_coverage_summary.csv` — the same counts for each of the 19 codes.

**Correction.** Before this version the table came from a scan of whatever `.pdb` files were
in `results/`. It included 352 residues from ChiralFold's own mirror-image files and
24 duplicated rows, missed entries without a legacy-format file, and counted two centres
that are too flat to call (1KO0, 2H9E) as errors.

## Origin and fate of chirality errors (`archive_chirality/`)

| File | Contents |
|------|----------|
| `mismatch_origins.csv` | For each of the 15 entries: verdict (label or coordinates wrong), evidence, DOI |
| `d_label_history.csv`, `…_summary.json` | Name of each pre-2012 D residue in its first archived copy |
| `entries_<date>.csv.gz`, `flags_<date>.csv.gz` | Every chirality flag in every wwPDB validation report of that snapshot |
| `entry_details_<date>.csv.gz` | Method, processing site and release date of each entry |
| `flags_by_year_<date>.csv`, `archive_summary_<date>.json` | Flag counts by class and deposition year |
| `wrong_hand_by_year_method_<date>.csv` | Entries with a wrong-hand L residue, by deposition year and method |
| `chiralfold_vs_wwpdb.json` | ChiralFold's chirality check against the wwPDB flags on sampled entries |
| `wrong_hand_atom_names_<date>.csv`, `.json` | Whether the bonds of each wrong-hand L residue show exchanged atom names |
| `d_residues_named_as_l.csv` | Residues with an L name that the entry itself describes as D (not complete) |
| `fate_<from>_<to>_<problem>.csv`, `.json` | What became of each Cα flagged in the earlier snapshot |

`error_classification.json` — counts derived from `mismatch_origins.csv`.

## Superseded files

Kept for history. They describe the first survey, and their counts and error classes
(“29 errors in 16 structures”, “6 stereochemistry errors”) are wrong; use the files above.

`error_taxonomy.csv`, `error_taxonomy_expanded.csv`, `error_table_verified.csv`,
`error_correlation_data.json`, `CLASSIFICATION_README.md`, `DPR_EXPANSION_REPORT.md`,
`DPN_DAS_DAL_EXPANSION_REPORT.md`, `TARGETED_EXPANSION_REPORT.md`,
`EXPANDED_VERIFICATION_REPORT.md`, `robustness_statement.txt`, `bulletproof_outputs/`,
`d_survey_results.json`, `d_survey_run.log`, `survey_and_docking.png`

## Benchmark outputs

`childs2025_comparison.json` — ChiralFold vs AF3 on 41 sequences from
the Childs et al. (2025) DP19/DP9/DP12 systems and variants. 478 chiral
residues, 0 ChiralFold violations.

`molprobity_comparison.json` — ChiralFold auditor vs wwPDB/MolProbity
on 31 PDB structures spanning 0.48–3.4 Å. Regenerated after Probe-style
HN/HA placement and geometry-gated H-bonds (v3.5.x): mean `cf_clash` is
now ~27 (was ~265 from false 1–3 / deposited-H hits; interim topology-only
mean was ~24). Primary paper Rama calibration remains the n=362
era-representative set, not this 31-structure panel.

`ramachandran_363struct_v360_comparison.csv`, `…_summary.json` — the published
calibration set (`ramachandran_279struct_chainfix_comparison.csv`) re-audited with
v3.6.0. Outlier percentages differ on 3 of 363 structures; n=362 Spearman
ρ = 0.524, Pearson r = 0.854.

`summary.json` — Headline statistics consumed by the paper:
- 46 total benchmark sequences (31 pure D + 15 diastereomer)
- 467 chiral residues, 0 violations
- `fisher_p` is withdrawn: it used an assumed AF3 table and compares a
  construction rule with a prediction

`benchmark_data.csv`, `batch_results.csv` — Raw per-structure benchmark
results.

`folding_quality.png`, `mirror_binder_design.png`,
`mirror_pipeline_benchmark.png`, `molprobity_comparison.png`,
`benchmark_results.png`, `comparison_table.png`, `survey_and_docking.png`
— Publication figures generated by the corresponding benchmark scripts.

`docking/` — Raw outputs from the mirror-binder docking workflow.

`pdb50/` — 50-structure reference PDB set used for the auditor
calibration.

## Reference structures

The following PDB-format files are intentional artefacts and should not
be removed by `.gitignore`:

| File | Purpose |
|------|---------|
| `1CRN_D_mirror.pdb` | Crambin mirror-image reference |
| `1L2Y_D_mirror.pdb` | Trp-cage mirror-image reference (large structure for clash benchmark) |
| `1SHG_D_mirror.pdb` | SH3 mirror-image reference |
| `1UBQ_D_mirror.pdb` | Ubiquitin mirror-image reference |
| `3IWY.pdb` | MDM2:dPMI-γ complex (PDB original) |
| `3IWY_D_mirror.pdb` | Mirror-image binder candidate (1YCR derivative) |
| `5HHD_D_mirror.pdb` | 5HHD mirror-image reference |


## Coordinate caches (not in git)

Raw PDB downloads under `d_survey/` and `pdb50/` are **not** tracked (too large).
Re-download with `benchmarks/d_residue_survey.py` / `benchmarks/pdb_50_set.py` if needed.
Frozen verification outputs (`d_residue_verification.csv`, summaries) remain the publication source of truth.
mmCIF downloads cache under `mmcif_cache/` (gitignored); regenerate with:

```bash
python benchmarks/mmcif_d_residue_expansion.py --mode both
```
