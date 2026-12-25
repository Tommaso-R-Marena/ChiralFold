# Changelog

## [Unreleased]

### Corrected — the D-residue survey

The survey published with v3.6.0 and earlier (12,573 residues, 29 errors in 16
structures) was wrong in several ways and is replaced.

- It read whatever files were in a working directory. 352 residues came from
  ChiralFold's own mirror-image output, 24 rows were counted twice, and entries
  without a legacy-format file were missing.
- It counted two centres that are too flat to assign (1KO0, 2H9E) as errors.
- Its explanation of the errors was wrong for several entries, and the "14/14
  validated" check could not fail.
- The new survey reads every entry with a D-amino-acid code in the 1 January 2026
  archive copy: 13,277 residues, 28 with L coordinates in 15 entries (0.21%). The
  wwPDB validation reports flag all 28 already.
- For 18 of the 28 the label is wrong and for 4 the coordinates; 6 are unresolved
  (`results/archive_chirality/mismatch_origins.csv`).

### Added

- Archive-wide results: new wrong-hand L residues became rare around 2010 (0.63% of X-ray
  entries deposited in 2006-2009, 0.04% in 2010-2013), and 3 of the 576 centres flagged in
  December 2014 had been corrected by January 2026.
- `benchmarks/archive_chirality/`: reads the wwPDB validation reports of dated archive
  copies, follows each flagged centre over time, traces D labels to the first archived
  copy, and compares ChiralFold with the wwPDB flags.
- `benchmarks/af3_correction_geometry.py`: measures what each of the two ways of
  inverting a centre does to the local geometry.
- `chiralfold/data/ccd_chirality.json`: the hand each PDB chemical component should have
  at its Cα, measured from the component's own idealised coordinates and checked against
  its `chem_comp.type` (1,066 L, 120 D). Built by
  `benchmarks/build_ccd_chirality_table.py`; read through `chiralfold.ccd_chirality`.

### Changed

- The *Bioinformatics* manuscript is rewritten around the new results. Withdrawn claims:
  "first" or "only" audit, errors "invisible" to existing tools, ">91% coverage", six
  genuine stereochemistry errors, and the statistics on deposition year and clustering.
- `correct_af3_output` no longer moves Cα. It inverts a centre by reflecting Cβ and Hα
  across the N–Cα–C plane, moves the rest of the side chain rigidly (so a second
  stereocentre inside it keeps its hand), and turns χ1 to the setting that clashes least.
  The backbone, every bond length and every bond angle are now left exactly as they were;
  before, Cα moved about 1 Å and the mean C–N–Cα angle went from 121° to 147°.
- The auditor and the AF3 correction read the expected hand of a residue from the
  chemical component dictionary instead of from the ATOM/HETATM record. Correct modified
  L residues (CSO, CME, KCX, …) are no longer reported as wrong: 79 such reports in the
  317-entry comparison, now none. Residues whose component has no hand of its own are
  reported in the new `n_no_expectation` count rather than scored.
- `correct_chirality` returns `n_skipped` and `side_chains_moved` in every case.
- Ramachandran region types read the same table, so a D residue with a code outside the
  19 standard ones takes the mirrored contours. 356 archive entries hold such a
  component; of the calibration panels, two of the 363 structures do and none of the 31,
  and both of the two still give 0.0% outliers, so no reported value changes.

### Removed

- `benchmarks/independent_d_residue_verification.py`, `classify_d_errors.py`,
  `mmcif_d_residue_expansion.py` and their outputs, which produced the old numbers.

## [3.6.0] - 2026-07-31

Correctness and performance release. No published survey number changes: the
PDB-wide D-residue result (12,573 checkable residues, 29 mismatches, 16
structures, 0.23%) is produced by `benchmarks/independent_d_residue_verification.py`,
which imports no ChiralFold code, and was re-verified after every change in this
release (`python benchmarks/reproduce_d_residue_errors.py` → PASS).

### Fixed — correctness

- **C-terminal glycine built an extra residue.** `mixed_peptide_smiles` appended
  two fragments for a trailing `G` — a malformed carbamate `NC(=O)O` *and* the
  real `NCC(=O)O` — so every sequence ending in glycine was one residue too long
  (`d_peptide_smiles("G")` returned a two-unit molecule, formula `C3H6N2O3`
  instead of glycine's `C2H5NO2`). Affects `ChiralFold.predict`,
  `enumerate_diastereomers`, and `validate_diastereomer` for any G-terminated
  sequence. The three Childs et al. benchmark sequences contain no glycine, so
  `results/childs2025_comparison.json` (478 residues, 0 violations) is unchanged.
- **chi1 sign convention was inverted.** `rotamers.compute_chi1` returned the
  *negation* of the IUPAC/BioPython dihedral, so L side chains were scored
  against effectively mirrored rotamer wells: a residue in the common g- rotamer
  was read as g+ and counted as an outlier. On 3IWY the chi1 outlier rate falls
  from 55.7% to 5.4% and favoured from 43.7% to 93.4%. `compute_chi1` now agrees
  with `auditor._dihedral_deg` to machine precision (asserted in tests).
- **D-residues had no rotamer library at all.** `validate_rotamers` reported
  `n_residues_checked = 0` for every D-peptide. D-CCD codes (DAL…DVA, MED) now
  carry the mirrored chi1 wells, and common modified residues (MSE, HIE/HID/HIP,
  CYX/CYM, SEP/TPO/PTR) alias to their parents.
- **THR chi1 library omitted its most populated well.** g+ (62°, 49% of
  threonines per Lovell 2000) was missing, so roughly half of all THR residues
  scored as chi1 outliers.
- **Cβ-less residues were classified by an invented Cβ.** `af3_correct` fell back
  to an idealised *L*-configured pseudo-Cβ whose signed volume is positive by
  construction, producing a false violation for every D-residue with an
  unmodelled side chain — and a meaningless "correction" (reflecting Cα across an
  invented plane does not invert the real stereocentre). Detection now uses Hα
  when Cβ is absent, and otherwise reports the residue as `n_unassignable`.
- **Near-planar Cα tetrahedra were forced into a class.** `af3_correct` now
  applies the same `|V| < 0.05 Å³` guard the auditor uses.
- **Violations were keyed without the insertion code.** A violation at residue 47
  also "corrected" residue 47A. Keys are now
  `(model, chain, resseq, icode)` throughout.
- **Multi-model files were mis-handled, differently, in four places.**
  `af3_correct`, `interface_scorer` and `rotamers` read every model and then
  silently collapsed them by atom-name key (an NMR ensemble was analysed as one
  structure with *n* superimposed copies); the auditor read only model 1.
  `af3_correct` now detects and corrects every model; the other readers take the
  first model explicitly.
- **Mirroring an NMR ensemble flattened it.** `mirror_pdb` dropped
  `MODEL`/`ENDMDL`, emitting an *n*-model input as a single model containing *n*
  superimposed copies of every residue, and reporting `n_atoms` inflated by *n*.
  Model framing is preserved, and `TITLE`/`CRYST1`/`COMPND` header records are
  no longer discarded.
- **Residues modelled only as altloc B/C vanished.** The per-atom accept-list
  `{' ', 'A', '1'}` deleted every atom of such residues, and where alternates did
  exist it could keep the minority conformer or mix atoms from different
  alternates within one residue. Residues whose alternates touch (heavy atoms
  within 3.2 Å) now take one common label, the one with the highest summed
  occupancy. Choosing residue by residue is not enough: it joins bonded
  neighbours from different conformers (5E7B 26/27, C–N 2.24 Å) and superimposes
  ligands that share a site (8GEW `J1W`/`OLA`, clashscore 11 → 102). A ligand
  absent from the chosen conformer is left out; polymer residues never are.
  Scope: 12/13 repository structures are bit-identical, and across the 363
  structures of the wwPDB calibration the Ramachandran outlier percentage changes
  on 3 (see *Changed — calibration* below).
  `_pdbio.select_altlocs(policy="legacy")` reproduces the old behaviour so the
  effect on any number can be measured, not argued.
- **Insertion codes collided in `interface_scorer`.** De-duplication keyed on
  `(chain, resseq, name)` merged residues 47 and 47A.
- **Salt bridges were measured Cα–Cα at 4 Å**, a distance essentially never
  reached across an interface, so the term contributed zero on real complexes.
  Now measured between charged side-chain groups (Lys NZ; Arg NE/NH1/NH2;
  His ND1/NE2 vs Asp OD1/OD2, Glu OE1/OE2) per Barlow & Thornton (1983), counted
  once per residue pair, with a Cα fallback for backbone-only models.
- **Quoted mmCIF atom names kept their quotes**, so nucleic-acid names arrived as
  `"O5'` and matched nothing downstream.
- **`_random_patterns` could return fewer patterns than requested.** Rejection
  sampling gave up after `20 × n_samples` attempts; sampling is now exact.

### Changed — calibration

- **wwPDB Ramachandran calibration re-audited with v3.6.0** on the same 363
  structures: *n* = 362, Spearman ρ 0.521 → 0.524, Pearson r 0.853 → 0.854. The
  outlier percentage changes on 3 structures (2P86, 3AFB, 8SH9), all because of
  the alternate-location change; with `policy="legacy"` every audit value is
  identical to v3.5.1. → `results/ramachandran_363struct_v360_summary.json`.
- **MolProbity head-to-head regenerated** (31 of the 48 structures are under the
  script's size limit): panel mean clashscore 27.35 → 27.44.

### Changed — performance

Reproduce with `python benchmarks/compare_baseline_performance.py --baseline v3.5.1`
(spawns a git worktree at the baseline and times identical public-API code in both).

| Operation | v3.5.1 | v3.6.0 | Speedup |
|---|---|---|---|
| `audit_pdb`, 3IWY (1,589 atoms) | 87.3 ms | 22.2 ms | **3.9×** |
| `audit_pdb`, 6,356 atoms | 371.0 ms | 106.4 ms | **3.5×** |
| `audit_pdb`, 25,424 atoms | 1,628 ms | 448 ms | **3.6×** |
| `score_interface`, 1 copy | 97.6 ms | 31.6 ms | **3.1×** |
| `score_interface`, 16 copies | 1,425 ms | 233 ms | **6.1×** |
| `detect_chirality_violations` | 8.2 ms | 6.4 ms | 1.3× |
| Ramachandran classification (20k φ/ψ) | 175 ms | 6.9 ms | **25×** |
| `ChiralFold.predict` (AF3 benchmark, mean) | 17.6 s | 10.6 s | 1.7× |

- **Shared residue table.** The chirality, bond-geometry, Ramachandran and
  planarity checks rebuilt a per-residue `{name: xyz}` dict *each*; they now share
  one column-oriented `_ResidueTable` built once per audit.
- **Batched geometry kernels.** Signed volumes, bond lengths/angles and dihedrals
  are evaluated for all residues in one call each. `np.cross`/`np.linalg.norm` on
  3-vectors cost more in dispatch than arithmetic, and the audit made ~30 such
  calls per residue. Agreement with the scalar reference is asserted in tests.
- **Clash detection reordered and vectorised.** The KD-tree radius is now the
  largest distance that can actually overlap (`2·max(r) − 0.4`, not `2·max(r)`),
  cutting candidate pairs by ~27% by volume; candidates are then filtered by a
  vectorised overlap test, a packed-int `searchsorted` against the covalent
  exclusion set, and only then the per-pair H-bond geometry test (safe to defer —
  the H-bond rule can only *suppress* a clash).
- **Memoised residue topology.** Same-residue 1-2/1-3/1-4 exclusions are computed
  once per distinct `(resname, atom-name signature)` instead of by breadth-first
  search per residue.
- **Batched hydrogen placement.** Reduce-style HN/HA/HA2/HA3 placement is planned
  in one pass and evaluated in three batched calls.
- **KD-trees in `interface_scorer`.** The dense `(N_rec, N_lig)` distance matrix
  is gone: two 8,000-atom chains needed 1,349 MB and 5.6 s, and larger pairs could
  not be scored at all; the same query now takes 192 MB and 0.9 s.
- **Vectorised Ramachandran classification** (`ramachandran.classify_regions`),
  including the empirical-grid lookup.
- **Threaded force-field minimisation.** `MMFFOptimizeMoleculeConfs` /
  `UFFOptimizeMoleculeConfs` now run with `numThreads=0`; embedding was already
  multithreaded but minimisation dominated ensemble wall time.
- **Fewer parses per correction.** `correct_af3_output` parsed its input up to
  four times; it now parses once and re-reads only the file it wrote, to verify.

### Added

- `chiralfold/_pdbio.py` — one canonical fixed-column PDB reader shared by the
  auditor, corrector, interface scorer and rotamer validator, with explicit
  policies for models, water, insertion codes and alternate locations.
- `benchmarks/performance_benchmark.py` — throughput/scaling harness (offline;
  tiles a real deposited structure) → `results/performance_benchmark.json`.
- `benchmarks/compare_baseline_performance.py` — before/after comparison against
  any git revision via a throwaway worktree → `results/performance_comparison.json`.
- `benchmarks/altloc_policy_sensitivity.py` — measures the audit-level effect of
  the alternate-location policy change → `results/altloc_policy_sensitivity.json`.
- `benchmarks/expand_ramachandran_benchmark.py --ids-from CSV` — re-audits the
  structures of an earlier run, so a code change can be told apart from PDB growth.
- `tests/test_regressions_v360.py` — 45 regression tests covering the defects above,
  plus scalar-vs-batched equivalence for every vectorised kernel.
- `auditor.backbone_dihedrals`, `auditor.CHIRALITY_PLANAR_EPS`,
  `auditor.CLASH_OVERLAP_CUTOFF`, `ramachandran.classify_regions`, and
  `model._max_pairwise_distance_error` as documented API.
- `predict_from_mirror` / `verify_mirror_chirality` now report
  `max_pairwise_distance_error` — the *checkable* content of the isometry claim,
  where the pre-existing `rmsd_to_ideal_mirror` compares a reflection with itself
  and is 0 by construction.

## Unreleased

### Added
- **RCSB + AlphaFold DB fetch** (`chiralfold.fetch`): PDB ID, UniProt accession, or `AF-…-Fn` → local PDB for audit/correct/mirror (CLI, Web, HF Space when online).
- **mmCIF + FASTA inputs**: core `structure_io` converts mmCIF→PDB (no gemmi); FASTA with a UniProt header resolves via AFDB.
- CLI: `chiralfold fetch`, `audit --id`, `correct-af3 --id`; structure args accept `.pdb/.cif/.fasta`.

### Changed
- Overleaf/Bioinformatics package synced: clashscore + RCSB/AFDB fetch + Light/Dark Space notes in main Methods/Availability; SI Methods for clashscore and structure I/O; cover letter dated; highlights updated; zip rebuilt (main ~7 pp, SI ~10 pp).

### Fixed
- **Clash score false positives:** exclude covalent 1-2/1-3/1-4 via amino-acid topology (not a brittle 2.6 Å cutoff), skip proline amide H, ignore disulfides and donor–acceptor H-bonds, and fix amide-H placement. AFDB/PDB audits no longer report hundreds of fake clashes (e.g. LEU CA–CG).
- Clashscore: strip deposited hydrogens (re-add backbone HN only) and read **first MODEL only** — NMR/high-res files with explicit H no longer score every C–H bond as a clash.
- Amide-H builder is chain- and continuity-aware (no cross-chain H from another chain's carbonyl; insertion codes in residue keys); peptide 1–4 list includes C(i)–CB(i+1).
- **Probe-style Cα hydrogens:** place HA (residues with CB) and Gly HA2/HA3; exclude peptide/same-residue 1–5 contacts involving model H; H VDW 1.17 Å.
- **Geometry-gated H-bonds:** polar H···Acc only if ≤2.5 Å and angle ≥120°; heavy N···O only in 2.5–3.5 Å; HA never treated as donor.
- Regenerated `results/molprobity_comparison.json`, paper data copy, and `results/af3_experimental_systems.json` after the clashscore fix (mean `cf_clash` ~265 → ~27; panel wwPDB mean ~18).
- Windows CI `UnicodeDecodeError` when reading Colab notebooks (`tests/test_colab_publication.py` now forces UTF-8).
- `conda-recipe/meta.yaml` version bumped **3.4.0 → 3.5.1** to match PyPI.

### Added
- `audit_pdb(..., chain=)` and CLI `chiralfold audit --chain`; `audit_pdb` accepts mmCIF via `ensure_pdb_path`.
- Batch RCSB audit uses `fetch_rcsb` (PDB + mmCIF fallback) instead of raw `.pdb` urllib.
- Web / HF Space audit KPIs show Clashscore alongside chirality / Rama.
- Tests for Gly HA2/HA3, HA non-donor, and H-bond angle/distance gates.

### Changed
- README covers all headline results, Lean 4 proofs, and setup avenues (pip, conda, Docker, HF Space, Colab).
- Removed tracked bulk PDB caches (`results/d_survey/*.pdb`, `results/pdb50/*.pdb`), draft `ChiralFold_3/`, and duplicate root assets.
- Full live **mmCIF-only D-residue universe survey** (`benchmarks/mmcif_d_residue_expansion.py --mode both`): discovers RCSB entries lacking legacy `.pdb`, scans with gemmi; recovers 29/29 known errors and reports **9BC4** (DLE) as a new clear mismatch.
- `results/mmcif_only_universe_ids.json` discovery artefact.


All notable changes to this project are documented in this file.

## [Unreleased]

### Added
- mmCIF Colab: `demos/Reproduce_mmCIF_D_Residue_Survey.ipynb` (16 known-error structures → 29/29)
- Publication Colab schema CI (`tests/test_colab_publication.py`)
- Completed Aristotle Lean 4 package: orthogonal generalization, Examples.lean,
  paper Methods snippet (`formal/chirality_nogo/`)
- `docs/PYPI_PUBLISHING.md` — Trusted Publisher claim checklist + API-token fallback

### Fixed
- Results Dashboard AF3 cell (`correction.violations_after`); Lean “in progress” text
- Colab installs prefer `pip install chiralfold==3.5.1`
- Bioinformatics submission package bumped to v3.5.1; mmCIF limitation closed
- Gradio 4 / Python 3.9 CI: remove unsupported `gr.HTML(padding=...)` kwarg
- PyPI publish workflows accept optional `PYPI_API_TOKEN` and fail clearly when
  Trusted Publisher is not linked (`invalid-publisher`)

## [3.5.1] - 2026-07-20

### Added
- Reviewer-ready install path, 5-minute D-residue reproduce, clash-safety demos
- Hugging Face Space web UI with high-contrast theme + E2E web tests
- Cross-platform CI (Linux / macOS / Windows)

## [3.4.0] - 2026-06-22

### Added
- Docker image (`Dockerfile`, `docker-compose.yml`) for reproducible CLI usage
- Lean 4 formal chirality no-go proofs (`formal/chirality_nogo/`)
- Era-representative Ramachandran benchmark (n=362, chain-ID-fixed mmCIF converter)
- Full journal manuscript and bioRxiv preprint with expanded statistics
- GitHub Actions release workflow (PyPI sdist/wheel + GHCR Docker image)
- Pre-commit configuration, hardened CI coverage gate, and conda environment/recipe scaffolding
- One-click Bioinformatics Overleaf package plus fast toy dataset Colab demo
- AF3-mimetic resource benchmark documenting 100% correction recall, 0% residual violations, and ~37 ms total correction pipeline time

### Fixed
- mmCIF→PDB chain-ID truncation bug for multi-character chain identifiers
- Non-protein outlier exclusion documented for benchmark (5M2K)
- Package metadata and lock-file notes aligned to v3.4.0

### Changed
- Ramachandran headline benchmark: Spearman ρ=0.52, Pearson r=0.853 (n=362)
- Paper and preprint updated with formal verification and expanded MolProbity calibration
- README reorganized for install, API/CLI, demos, PyMOL visualization, testing, and submission-readiness workflows

## [3.2.3] - 2026-04-17

Prior stable release with benchmark reproducibility artifacts.
