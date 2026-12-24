#!/usr/bin/env bash
# Create a self-contained zip for Overleaf upload (compile without extra setup).
set -euo pipefail
cd "$(dirname "$0")"

ZIP=ChiralFold_Bioinformatics_Overleaf.zip
REPO_ROOT="$(cd ../../.. && pwd)"

echo "==> Syncing bundled benchmark data..."
for f in d_residue_verification.csv \
         af3_resource_benchmark.json \
         performance_benchmark.json \
         performance_comparison.json \
         altloc_policy_sensitivity.json \
         molprobity_comparison.json \
         archive_chirality/mismatch_origins.csv \
         archive_chirality/wrong_hand_by_year_method_20260101.csv; do
  if [ -f "$REPO_ROOT/results/$f" ]; then
    cp "$REPO_ROOT/results/$f" "data/$(basename "$f")"
  fi
done

echo "==> Regenerating figures (optional; uses bundled data/)..."
if python3 figures/generate_figures.py 2>/dev/null; then
  echo "    Figures OK"
else
  echo "    Skipped figure regen (using committed PNGs)"
fi

echo "==> Creating Overleaf zip..."
rm -f "$ZIP"
zip -r "$ZIP" \
  chiralfold_bioinformatics.tex \
  supplementary_material.tex \
  references.bib \
  oup-authoring-template.cls \
  oup-abbrvnat.bst \
  figures/*.png \
  figures/generate_figures.py \
  data/af3_resource_benchmark.json \
  data/altloc_policy_sensitivity.json \
  data/d_residue_verification.csv \
  data/mismatch_origins.csv \
  data/molprobity_comparison.json \
  data/performance_benchmark.json \
  data/performance_comparison.json \
  data/ramachandran_279struct_chainfix_comparison.csv \
  data/wrong_hand_by_year_method_20260101.csv \
  README_SUBMISSION.md \
  OVERLEAF.md

echo "==> Done: $(pwd)/$ZIP"
echo "Upload this zip to Overleaf (New Project -> Upload Project)."
echo "Set main document to: chiralfold_bioinformatics.tex"
echo "Compile with pdfLaTeX + BibTeX (Overleaf default)."
