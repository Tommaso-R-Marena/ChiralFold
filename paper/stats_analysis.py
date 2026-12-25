#!/usr/bin/env python3
"""
ChiralFold journal-submission statistical extensions.

Reads source data from raw GitHub URLs (with local fallback) and writes
all derived statistics to stats_extended.json. Reproducible with seed 42.

Phases:
  1A Ramachandran agreement (Spearman, Pearson, Bland-Altman, OLS, bootstrap)

Phases 1B-1F (deposition year, resolution, signed-volume mixture, clustering of errors by
CCD code) were withdrawn. They used the first D-residue survey, which was contaminated,
and 1E split the codes into "error-prone" and "clean" by the errors it then tested.
The current survey statistics are in results/d_residue_verification_summary.json.
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import numpy as np
from scipy import stats

SEED = 42
RAW_BASE = "https://raw.githubusercontent.com/Tommaso-R-Marena/ChiralFold/master"
LOCAL_BASE = Path(__file__).resolve().parent.parent

FILES = {
    "molprobity_comparison.json": "results/molprobity_comparison.json",
}


def fetch(name: str) -> bytes:
    """Get a source file, preferring the local repo, then the raw GitHub URL."""
    rel = FILES[name]
    local = LOCAL_BASE / rel
    if local.exists():
        return local.read_bytes()
    url = f"{RAW_BASE}/{rel}"
    with urllib.request.urlopen(url) as r:
        return r.read()


def load_json(name: str):
    return json.loads(fetch(name).decode("utf-8"))


# ---------- 1A: Ramachandran agreement ----------
def phase_1A(out: dict) -> None:
    print("\n=== 1A: Ramachandran outlier agreement (n=31) ===")
    mp = load_json("molprobity_comparison.json")
    cf = np.array([row["cf_rama_outlier"] for row in mp], dtype=float)
    ww = np.array([row["wwpdb_rama_outlier"] for row in mp], dtype=float)
    n = len(cf)
    print(f"n = {n}")

    rho, p_rho = stats.spearmanr(cf, ww)
    r, p_r = stats.pearsonr(cf, ww)
    print(f"Spearman rho = {rho:.4f}, p = {p_rho:.4g}")
    print(f"Pearson  r   = {r:.4f}, p = {p_r:.4g}")

    diff = cf - ww
    mean_diff = float(np.mean(diff))
    sd_diff = float(np.std(diff, ddof=1))
    loa_lo = mean_diff - 1.96 * sd_diff
    loa_hi = mean_diff + 1.96 * sd_diff
    se_mean = sd_diff / np.sqrt(n)
    tcrit = stats.t.ppf(0.975, n - 1)
    ci_lo = mean_diff - tcrit * se_mean
    ci_hi = mean_diff + tcrit * se_mean
    print(f"Bland-Altman mean diff = {mean_diff:.4f} (95% CI {ci_lo:.4f} .. {ci_hi:.4f})")
    print(f"             LoA       = [{loa_lo:.4f}, {loa_hi:.4f}]")

    ols = stats.linregress(ww, cf)
    slope = float(ols.slope)
    intercept = float(ols.intercept)
    r2 = float(ols.rvalue**2)
    p_ols = float(ols.pvalue)
    print(f"OLS: cf = {intercept:.4f} + {slope:.4f} * ww;  R^2 = {r2:.4f}, p = {p_ols:.4g}")

    rng = np.random.default_rng(SEED)
    boot_rhos = np.empty(10000)
    idx = np.arange(n)
    for i in range(10000):
        s = rng.choice(idx, size=n, replace=True)
        if np.std(cf[s]) == 0 or np.std(ww[s]) == 0:
            boot_rhos[i] = np.nan
            continue
        boot_rhos[i] = stats.spearmanr(cf[s], ww[s]).statistic
    boot_rhos = boot_rhos[~np.isnan(boot_rhos)]
    boot_lo, boot_hi = np.percentile(boot_rhos, [2.5, 97.5])
    print(f"Bootstrap (n=10000) Spearman rho 95% CI = [{boot_lo:.4f}, {boot_hi:.4f}]")

    out.update({
        "spearman_rho": float(rho),
        "spearman_p": float(p_rho),
        "pearson_r": float(r),
        "pearson_p": float(p_r),
        "bland_altman_mean_diff": mean_diff,
        "bland_altman_sd_diff": sd_diff,
        "bland_altman_loa_lower": float(loa_lo),
        "bland_altman_loa_upper": float(loa_hi),
        "bland_altman_ci_lower": float(ci_lo),
        "bland_altman_ci_upper": float(ci_hi),
        "ols_slope": slope,
        "ols_intercept": intercept,
        "ols_r2": r2,
        "ols_p": p_ols,
        "bootstrap_spearman_ci_lower": float(boot_lo),
        "bootstrap_spearman_ci_upper": float(boot_hi),
        "rama_n_paired": int(n),
        "cf_rama_outlier_mean": float(np.mean(cf)),
        "ww_rama_outlier_mean": float(np.mean(ww)),
    })


def main():
    np.random.seed(SEED)
    out = {"seed": SEED}
    phase_1A(out)

    # Save
    out_path = Path(__file__).resolve().parent / "stats_extended.json"
    out_path.write_text(json.dumps(out, indent=2, default=float))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
