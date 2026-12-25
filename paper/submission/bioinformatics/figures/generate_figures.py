#!/usr/bin/env python3
"""
Generate all figures for the Bioinformatics submission package.

Reads bundled CSV/JSON from ../data/ (self-contained for Overleaf upload).
Outputs PNG files into this directory.

Usage:
    python figures/generate_figures.py
"""

from __future__ import annotations

import csv
import json
import os
from collections import Counter
from typing import Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, "..", "data"))

PAL = {
    "error_prone": "#EF4444",
    "clean": "#0D9488",
    "muted": "#64748B",
    "navy": "#1E293B",
    "amber": "#F59E0B",
    "xray": "#3B82F6",
    "nmr": "#0E7490",
    "cryoem": "#10B981",
}

_DPI = 300


def _savefig(fig: plt.Figure, out: str) -> None:
    fig.savefig(out, dpi=_DPI, bbox_inches="tight")


def _style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


BLUE, ORANGE, INK, INK2, GRID, SOFT = "#257de0", "#f47230", "#191919", "#666666", "#e3e3e3", "#c9c9c9"


def _rows(name: str) -> List[Dict[str, str]]:
    with open(os.path.join(DATA, name)) as fp:
        return list(csv.DictReader(fp))


def _quiet(ax: plt.Axes, grid: str) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(SOFT)
    ax.tick_params(colors=INK2, labelsize=8, length=0)
    ax.grid(axis=grid, color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)


def figure1_errors_by_year() -> str:
    """Share of entries with a wrong-hand L residue by deposition year, X-ray and EM."""
    rows = _rows("wrong_hand_by_year_method_20260101.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.9, 1.0]})
    for ax, method, title in ((axes[0], "X-ray", "(a) X-ray"), (axes[1], "EM", "(b) Electron microscopy")):
        sel = [r for r in rows if r["method"] == method and int(r["year"] or 0) >= 1990 and int(r["entries"]) >= 100]
        ax.bar([int(r["year"]) for r in sel],
               [100.0 * int(r["entries_with_wrong_hand_L_label_CA"]) / int(r["entries"]) for r in sel],
               width=0.72, color=BLUE)
        ax.set_title(title, loc="left", fontsize=9, color=INK, fontweight="bold")
        ax.set_xlabel("Deposition year", fontsize=8.5, color=INK2)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=8 if method == "X-ray" else 5))
        _quiet(ax, "y")
    axes[0].set_ylabel("Entries with a\nwrong-hand L residue (%)", fontsize=8.5, color=INK2)
    fig.tight_layout(w_pad=1.6)
    path = os.path.join(HERE, "fig1_errors_by_year.png")
    _savefig(fig, path)
    plt.close(fig)
    return path


def figure2_signed_volume() -> str:
    """Signed C-alpha volume of every checkable D residue; mismatches split by verdict."""
    rows = [r for r in _rows("d_residue_verification.csv") if r["has_all_atoms"] == "True"]
    verdict = {(r["pdb_id"], x): r["verdict"] for r in _rows("mismatch_origins.csv") for x in r["residues"].split(";")}
    bins = np.arange(-4.2, 4.21, 0.1)
    v = np.array([float(r["signed_volume"]) for r in rows])
    fig, ax = plt.subplots(figsize=(5.0, 3.1))
    ax.hist(v[v <= 1.0], bins=bins, color=BLUE)
    wrong = [r for r in rows if r["is_error"] == "True"]
    ax.hist([float(r["signed_volume"]) for r in wrong], bins=bins, color=ORANGE)
    ax.axvspan(-1.0, 1.0, color=GRID, alpha=0.55, zorder=0, linewidth=0)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 1.4e4)
    ax.set_xlim(-4.2, 4.2)
    ax.minorticks_off()
    n = Counter(verdict[r["pdb_id"], r["chain"] + r["resnum"]] for r in wrong)
    ax.text(2.65, 60, f"{len(wrong)} residues with L coordinates\n{n['label wrong']}: label wrong\n"
            f"{n['coordinates wrong']}: coordinates wrong\n{n['unresolved']}: unresolved",
            ha="center", va="bottom", fontsize=7.6, color=INK)
    ax.text(-2.5, 5200, f"{int((v < -1).sum()):,} D", ha="center", va="bottom", fontsize=8, color=INK)
    ax.text(0, 60, f"{int((abs(v) <= 1).sum())} too flat\nto call", ha="center", va="bottom", fontsize=7.6, color=INK)
    ax.set_xlabel("Signed C\u03b1 volume (\u00c5\u00b3)", fontsize=8.5, color=INK2)
    ax.set_ylabel("D-labelled residues (log scale)", fontsize=8.5, color=INK2)
    _quiet(ax, "y")
    fig.tight_layout()
    path = os.path.join(HERE, "fig2_signed_volume.png")
    _savefig(fig, path)
    plt.close(fig)
    return path


def figure4_bland_altman() -> str:
    with open(os.path.join(DATA, "molprobity_comparison.json")) as fp:
        rows = json.load(fp)

    cf = np.array([r["cf_rama_outlier"] for r in rows], dtype=float)
    ww = np.array([r["wwpdb_rama_outlier"] for r in rows], dtype=float)
    mean = (cf + ww) / 2.0
    diff = cf - ww
    bias = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1))
    loa_lo, loa_hi = bias - 1.96 * sd, bias + 1.96 * sd

    method_labels: List[str] = []
    method_colors: List[str] = []
    for r in rows:
        m = (r.get("method") or "").upper()
        if "NMR" in m:
            method_labels.append("NMR")
            method_colors.append(PAL["nmr"])
        elif "ELECTRON" in m or "CRYO" in m:
            method_labels.append("Cryo-EM")
            method_colors.append(PAL["cryoem"])
        else:
            method_labels.append("X-ray")
            method_colors.append(PAL["xray"])

    fig, ax = plt.subplots(figsize=(8, 5))
    for method, color in [
        ("X-ray", PAL["xray"]),
        ("NMR", PAL["nmr"]),
        ("Cryo-EM", PAL["cryoem"]),
    ]:
        mask = [lbl == method for lbl in method_labels]
        if not any(mask):
            continue
        ax.scatter(
            mean[mask],
            diff[mask],
            c=color,
            s=55,
            alpha=0.85,
            edgecolor=PAL["navy"],
            linewidth=0.5,
            label=method,
            zorder=3,
        )

    ax.axhline(bias, color=PAL["navy"], linewidth=1.2, linestyle="-", zorder=2)
    ax.axhline(loa_lo, color=PAL["error_prone"], linestyle="--", linewidth=0.9, zorder=2)
    ax.axhline(loa_hi, color=PAL["error_prone"], linestyle="--", linewidth=0.9, zorder=2)
    se = sd / np.sqrt(len(diff)) * 1.96
    ax.fill_between(
        [mean.min() - 0.5, mean.max() + 0.5],
        bias - se,
        bias + se,
        color=PAL["muted"],
        alpha=0.15,
        zorder=1,
    )

    ax.set_xlabel("Mean outlier %")
    ax.set_ylabel("Difference (ChiralFold − wwPDB) %")
    ax.text(
        0.98,
        0.97,
        f"Bias = {bias:.3f}%\nLoA = [{loa_lo:.2f}, {loa_hi:.2f}]%",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8,
        color=PAL["navy"],
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": PAL["muted"], "alpha": 0.9},
    )
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    _style_axes(ax)
    fig.tight_layout()
    out = os.path.join(HERE, "fig4_bland_altman.png")
    _savefig(fig, out)
    plt.close(fig)
    return out


def figure6_ramachandran_expanded() -> str:
    rows = []
    with open(os.path.join(DATA, "ramachandran_279struct_chainfix_comparison.csv")) as fp:
        for r in csv.DictReader(fp):
            if r["pdb_id"] == "5M2K":
                continue
            rows.append(r)

    cf = np.array([float(r["chiralfold_rama_outlier_pct"]) for r in rows])
    ww = np.array([float(r["wwpdb_rama_outlier_pct"]) for r in rows])
    rho, rho_p = stats.spearmanr(cf, ww)

    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.scatter(ww, cf, s=24, alpha=0.72, color=PAL["xray"], edgecolor=PAL["navy"], linewidth=0.3)
    lim = max(cf.max(), ww.max(), 1.0) * 1.08
    ax.plot([0, lim], [0, lim], "--", linewidth=0.9, color=PAL["muted"], label="y = x")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("wwPDB Ramachandran outlier (%)")
    ax.set_ylabel("ChiralFold Ramachandran outlier (%)")
    ax.text(
        0.05,
        0.95,
        f"Spearman ρ = {rho:.2f}\np = {rho_p:.2g}\nn = {len(rows)}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        color=PAL["navy"],
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "edgecolor": PAL["muted"], "alpha": 0.92},
    )
    ax.legend(loc="lower right", fontsize=9, frameon=False)
    _style_axes(ax)
    fig.tight_layout()
    out = os.path.join(HERE, "fig6_ramachandran_expanded.png")
    _savefig(fig, out)
    plt.close(fig)
    return out


def figure7_af3_resource_benchmark() -> str:
    with open(os.path.join(DATA, "af3_resource_benchmark.json")) as fp:
        data = json.load(fp)

    ops = data["operations"]
    pipeline_ms = ops["full_correct_af3_output_pipeline"]["total_wall_time_s"] * 1000.0
    detection_ms = ops["detection"]["total_wall_time_s"] * 1000.0
    correction_ms = ops["correction"]["total_wall_time_s"] * 1000.0
    residual = data["post_correction_residual_violation_rate_pct"]
    recall = data["aggregate_detection_recall_pct"]
    corrected = data["aggregate_corrected_to_expected_signed_volume_pct"]

    fig, (ax_acc, ax_time) = plt.subplots(1, 2, figsize=(10, 4.2))

    acc_labels = ["Detection recall", "Corrected sign", "Residual violations"]
    acc_vals = [recall, corrected, residual]
    acc_colors = [PAL["clean"], PAL["clean"], PAL["muted"]]
    bars = ax_acc.bar(
        acc_labels,
        acc_vals,
        color=acc_colors,
        edgecolor=PAL["navy"],
        linewidth=0.6,
        width=0.6,
    )
    ax_acc.set_ylim(0, 110)
    ax_acc.set_ylabel("Percent (%)")
    for bar, value in zip(bars, acc_vals):
        ax_acc.text(
            bar.get_x() + bar.get_width() / 2,
            min(value + 3, 104),
            f"{value:.0f}%",
            ha="center",
            va="bottom",
            fontsize=9,
            color=PAL["navy"],
        )
    _style_axes(ax_acc)
    plt.setp(ax_acc.get_xticklabels(), rotation=20, ha="right", fontsize=9)

    time_labels = ["Detection", "Correction", "Full pipeline"]
    time_vals = [detection_ms, correction_ms, pipeline_ms]
    time_colors = [PAL["xray"], PAL["amber"], PAL["navy"]]
    time_bars = ax_time.bar(
        time_labels,
        time_vals,
        color=time_colors,
        edgecolor=PAL["navy"],
        linewidth=0.6,
        width=0.55,
    )
    ax_time.set_ylabel("Wall time (ms)")
    ymax = max(time_vals) * 1.25
    ax_time.set_ylim(0, ymax)
    for bar, value in zip(time_bars, time_vals):
        ax_time.text(
            bar.get_x() + bar.get_width() / 2,
            value + ymax * 0.02,
            f"{value:.1f}",
            ha="center",
            va="bottom",
            fontsize=8,
            color=PAL["navy"],
        )
    _style_axes(ax_time)
    plt.setp(ax_time.get_xticklabels(), rotation=20, ha="right", fontsize=9)

    fig.tight_layout()
    out = os.path.join(HERE, "fig7_af3_resource_benchmark.png")
    _savefig(fig, out)
    plt.close(fig)
    return out


def figure8_performance() -> str:
    """Auditor scaling and before/after speedups (v3.5.1 → v3.6.0)."""
    with open(os.path.join(DATA, "performance_benchmark.json")) as fp:
        bench = json.load(fp)
    with open(os.path.join(DATA, "performance_comparison.json")) as fp:
        comp = json.load(fp)

    fig, (ax_scale, ax_speed) = plt.subplots(1, 2, figsize=(10, 4.0))

    # ── (a) wall time vs structure size, with an ideal-linear guide ──────
    atoms = np.array([r["n_atoms"] for r in bench["audit_scaling"]], dtype=float)
    total = np.array(
        [r["audit_pdb"]["median_ms"] for r in bench["audit_scaling"]], dtype=float
    )
    clash = np.array(
        [r["clashes"]["median_ms"] for r in bench["audit_scaling"]], dtype=float
    )
    parse = np.array(
        [r["parse"]["median_ms"] for r in bench["audit_scaling"]], dtype=float
    )
    backbone = np.array(
        [
            sum(
                r[k]["median_ms"]
                for k in ("chirality", "bond_geometry", "ramachandran", "planarity")
            )
            for r in bench["audit_scaling"]
        ],
        dtype=float,
    )

    ax_scale.plot(atoms, total, "o-", color=PAL["navy"], lw=1.6, ms=5,
                  label="audit_pdb (total)")
    ax_scale.plot(atoms, clash, "s--", color=PAL["error_prone"], lw=1.2, ms=4,
                  label="clash detection")
    ax_scale.plot(atoms, parse, "^--", color=PAL["xray"], lw=1.2, ms=4,
                  label="PDB parse")
    ax_scale.plot(atoms, backbone, "d--", color=PAL["clean"], lw=1.2, ms=4,
                  label="backbone checks")
    ideal = total[0] * atoms / atoms[0]
    ax_scale.plot(atoms, ideal, ":", color=PAL["muted"], lw=1.2, label="linear (ideal)")

    ax_scale.set_xscale("log")
    ax_scale.set_yscale("log")
    ax_scale.set_xlabel("Atoms in structure")
    ax_scale.set_ylabel("Wall time (ms)")
    # Tick only at the measured sizes: the default log locator crowds the axis
    # with 2×10^3 / 3×10^3 / 4×10^3 labels that overlap at this figure width.
    ax_scale.set_xticks(atoms)
    ax_scale.set_xticklabels([f"{int(a):,}" for a in atoms], fontsize=8)
    ax_scale.set_xticks([], minor=True)
    ax_scale.legend(fontsize=7.5, frameon=False, loc="upper left")
    _style_axes(ax_scale)
    ax_scale.set_title("(a) Auditor scaling", fontsize=10, color=PAL["navy"])

    # ── (b) speedup by operation ────────────────────────────────────────
    labels, speedups = [], []
    for row in comp["audit_scaling"]:
        labels.append(f"audit\n{row['n_atoms']:,} atoms")
        speedups.append(row["speedup"])
    for row in comp["interface_scaling"]:
        if row["copies"] in (1, 16):
            labels.append(f"interface\n{row['copies']}×")
            speedups.append(row["speedup"])
    labels.append("chirality\ndetection")
    speedups.append(comp["pipelines"]["detect_chirality_violations"]["speedup"])

    colors = [PAL["navy"]] * len(comp["audit_scaling"]) + [PAL["xray"]] * 2 + [PAL["clean"]]
    bars = ax_speed.bar(range(len(speedups)), speedups, color=colors,
                        edgecolor=PAL["navy"], linewidth=0.6, width=0.66)
    ax_speed.axhline(1.0, color=PAL["muted"], lw=1.0, ls="--")
    ax_speed.set_xticks(range(len(labels)))
    ax_speed.set_xticklabels(labels, fontsize=7)
    ax_speed.set_ylabel("Speedup vs v3.5.1 (×)")
    ax_speed.set_ylim(0, max(speedups) * 1.28)
    for bar, value in zip(bars, speedups):
        ax_speed.text(bar.get_x() + bar.get_width() / 2,
                      value + max(speedups) * 0.03, f"{value:.1f}×",
                      ha="center", va="bottom", fontsize=8, color=PAL["navy"])
    _style_axes(ax_speed)
    ax_speed.set_title("(b) Speedup by operation", fontsize=10, color=PAL["navy"])

    fig.tight_layout()
    out = os.path.join(HERE, "fig8_performance.png")
    _savefig(fig, out)
    plt.close(fig)
    return out


def main() -> int:
    for draw in (figure1_errors_by_year, figure2_signed_volume, figure4_bland_altman,
                 figure6_ramachandran_expanded, figure7_af3_resource_benchmark, figure8_performance):
        print(f"wrote {draw()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
