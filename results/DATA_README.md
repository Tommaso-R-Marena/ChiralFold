# ChiralFold — Results Directory

This directory contains the data artefacts produced by the benchmark
scripts in `benchmarks/`. Numeric files (`*.csv`, `*.json`) are
canonical, frozen outputs and should not be edited manually. PDB files
included here are intentional reference structures used by the mirror
pipeline and auditor benchmarks.

## D-amino acid chirality verification

`d_residue_verification.csv` — 12,574 rows, one per D-amino acid residue
encountered in the PDB-wide survey (12,573 checkable + 1
incomplete-backbone row). Columns:

| Column | Description |
|--------|-------------|
| `pdb_id` | 4-character PDB accession code |
| `chain` | Chain identifier |
| `resnum` | Residue sequence number |
| `resname` | D-amino acid 3-letter code (DAL, DAR, DAS, etc.) |
| `one_letter` | One-letter amino acid code |
| `has_all_atoms` | Whether N, CA, C, CB are all present |
| `signed_volume` | Signed tetrahedron volume (negative = D, positive = L) |
| `chirality` | Classification: D, L, flat, or incomplete |
| `is_error` | True if labelled D but coordinates show L |
| `n_xyz` / `ca_xyz` / `c_xyz` / `cb_xyz` | Raw atomic coordinates |

Signed volume convention:
```
signed_volume = dot(N − CA, cross(C − CA, CB − CA))
```
Negative → D-chirality (expected for D-labelled residues); positive →
L-chirality (annotation/coordinate mismatch).

`d_residue_verification_summary.json` — Aggregate statistics:
- 12,573 checkable D-residues across 4,616 PDB files
- 12,544 correctly D (negative signed volume)
- **29 D-label/L-coordinate mismatches** in **16 structures**
- Error rate: **0.23%**

## Error classification

`error_classification.json` — Per-error category assignment cross-referenced against deposition metadata, COMPND records, SEQRES, and primary literature.

`error_taxonomy.csv` and `error_taxonomy_expanded.csv` — Tabular form of the same classification, with the expanded survey adding the post-2005 cases (2RMI, 2W76, 3RIT, 2H9E).

`error_table_verified.csv` — Per-structure reclassification table including signed volumes, B-factors, ALTLOC flags, and the biological evidence used to assign the category.

`error_correlation_data.json` — Mann-Whitney U statistics and deposition-year regressions used in the discussion (U = 278, p = 0.0027 on the initial 12-structure survey).

`CLASSIFICATION_README.md` — Narrative description of the four error categories (Stereochem, CCD-Code, Mislabel, Borderline).

`DPR_EXPANSION_REPORT.md`, `DPN_DAS_DAL_EXPANSION_REPORT.md`, `TARGETED_EXPANSION_REPORT.md`, `EXPANDED_VERIFICATION_REPORT.md` — Narrative reports documenting how the survey was expanded from the initial 231 PDB files to >91% coverage of each CCD code (4,616 files total).

## Code-level coverage

`ccd_code_coverage_summary.csv` — 18 rows × 12 columns, one row per
standard D-amino acid CCD code:

| Column | Description |
|--------|-------------|
| `ccd_code` | Three-letter CCD code |
| `rcsb_total_entries` | Total PDB entries containing this code |
| `entries_surveyed` | Entries downloaded and verified |
| `coverage_pct` | `entries_surveyed / rcsb_total_entries × 100` |
| `mmcif_only_unavailable` | Entries only available as mmCIF (excluded) |
| `residues_checked` | Individual Cα chirality checks |
| `n_errors` | D-labelled residues with confirmed L-stereochemistry |
| `n_error_structures` | Distinct PDB IDs containing at least one error |
| `error_structures` | Semicolon-separated list of those PDB IDs |
| `error_rate_pct` | `n_errors / residues_checked × 100` |
| `status` | `error-prone` (n_errors > 0) or `confirmed-clean` |
| `biological_context` | Plain-English summary |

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
- Canonical Fisher's exact p = **6.66 × 10⁻¹⁴⁴**

`benchmark_data.csv`, `batch_results.csv` — Raw per-structure benchmark
results.

`folding_quality.png`, `mirror_binder_design.png`,
`mirror_pipeline_benchmark.png`, `molprobity_comparison.png`,
`benchmark_results.png`, `comparison_table.png`, `survey_and_docking.png`
— Publication figures generated by the corresponding benchmark scripts.

`robustness_statement.txt` — Five independent robustness checks
described in the paper's *Robustness Verification* subsection.

`d_survey/` and `d_survey_results.json`, `d_survey_run.log` —
PDB-survey raw outputs and run log.

`bulletproof_outputs/` — Per-structure outputs from
`benchmarks/bulletproof_verification.py`.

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
