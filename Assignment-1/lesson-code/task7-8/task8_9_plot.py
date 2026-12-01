#!/usr/bin/env python3
"""Tasks 8 & 9: Generate benchmark figures and print empirical log-log complexity slopes."""

import csv
import math
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT_DIR = SCRIPT_DIR.parent.parent
RESULTS_DIR = ROOT_DIR / "lesson-results"
FIG_DIR = RESULTS_DIR / "figures"
REPORT_FIG_DIR = ROOT_DIR / "lesson-report" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
REPORT_FIG_DIR.mkdir(parents=True, exist_ok=True)

with (RESULTS_DIR / "task7_benchmark_results.csv").open("r", newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

n_vals = np.array([int(r["n"]) for r in rows], dtype=float)
p_vals = np.array([int(r["padded_n"]) for r in rows], dtype=float)
qs_us = np.array([float(r["qs_mean_us"]) for r in rows], dtype=float)
ms_us = np.array([float(r["ms_mean_us"]) for r in rows], dtype=float)
conv_ms = np.array([float(r["conv_mean_ms"]) for r in rows], dtype=float)
str_ms = np.array([float(r["strassen_mean_ms"]) for r in rows], dtype=float)
speedups = np.array([float(r["mm_speedup"]) for r in rows], dtype=float)

# Empirical log-log slope fits
qs_slope, _ = np.polyfit(np.log10(n_vals), np.log10(qs_us), 1)
ms_slope, _ = np.polyfit(np.log10(n_vals), np.log10(ms_us), 1)
mask_conv = n_vals >= 118
mask_pow2 = (n_vals >= 128) & ((p_vals / n_vals) <= 1.05)
conv_slope, _ = np.polyfit(np.log10(n_vals[mask_conv]), np.log10(conv_ms[mask_conv]), 1)
str_slope_all, _ = np.polyfit(np.log10(n_vals[mask_conv]), np.log10(str_ms[mask_conv]), 1)
str_slope_pow2, _ = np.polyfit(np.log10(n_vals[mask_pow2]), np.log10(str_ms[mask_pow2]), 1)

plt.rcParams.update({
    "figure.dpi": 140,
    "savefig.dpi": 300,
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "normal",
    "axes.labelsize": 10.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "legend.framealpha": 0.95,
    "legend.edgecolor": "#cccccc",
})


def save_fig(fig, filename: str) -> None:
    out = FIG_DIR / filename
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(out, REPORT_FIG_DIR / filename)


def plot_sorting() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))

    ax1.plot(n_vals, qs_us, "o-", color="#1a1a1a", linewidth=1.7, markersize=5.5, label="Quick Sort")
    ax1.plot(n_vals, ms_us, "s--", color="#2b5c8f", linewidth=1.7, markersize=5.5, label="Merge Sort")
    ax1.set_title("Sorting Time vs. Matrix Size (Linear)")
    ax1.set_xlabel("Row Size n")
    ax1.set_ylabel("Mean Time (us)")
    ax1.legend(loc="upper left")

    n_grid = np.linspace(n_vals.min(), n_vals.max(), 200)
    ref_n2 = qs_us[0] * (n_grid / n_vals[0]) ** 2.0
    ref_nlogn = ms_us[0] * (n_grid * np.log2(n_grid)) / (n_vals[0] * np.log2(n_vals[0]))

    ax2.loglog(n_vals, qs_us, "o-", color="#1a1a1a", lw=1.7, ms=5.5, label=f"Quick Sort (slope = {qs_slope:.2f})")
    ax2.loglog(n_grid, ref_n2, ":", color="#666666", lw=1.3, label="O(n^2) reference")
    ax2.loglog(n_vals, ms_us, "s--", color="#2b5c8f", lw=1.7, ms=5.5, label=f"Merge Sort (slope = {ms_slope:.2f})")
    ax2.loglog(n_grid, ref_nlogn, "-.", color="#7c98b6", lw=1.3, label="O(n log n) reference")
    ax2.set_title("Sorting Scaling (Log-Log)")
    ax2.set_xlabel("Row Size n")
    ax2.set_ylabel("Mean Time (us)")
    ax2.legend(loc="upper left", fontsize=8.8)

    plt.tight_layout()
    save_fig(fig, "fig1_sorting_comparison.png")


def plot_matmul() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))

    ax1.plot(n_vals, conv_ms, "o-", color="#1a1a1a", linewidth=1.7, markersize=5.5, label="Conventional O(n^3)")
    ax1.plot(n_vals, str_ms, "s--", color="#2b5c8f", linewidth=1.7, markersize=5.5, label="Strassen (cutoff = 64)")
    ax1.set_title("Matrix Multiplication Time vs. Size (Linear)")
    ax1.set_xlabel("Matrix Dimension n")
    ax1.set_ylabel("Mean Time (ms)")
    ax1.legend(loc="upper left")

    n_grid = np.linspace(n_vals.min(), n_vals.max(), 200)
    anchor = 2 if len(n_vals) > 2 else 0
    ref_n3 = conv_ms[anchor] * (n_grid / n_vals[anchor]) ** 3.0
    ref_str = str_ms[anchor] * (n_grid / n_vals[anchor]) ** math.log2(7)

    ax2.loglog(n_vals, conv_ms, "o-", color="#1a1a1a", lw=1.7, ms=5.5, label=f"Conventional (slope = {conv_slope:.2f})")
    ax2.loglog(n_vals, str_ms, "s--", color="#2b5c8f", lw=1.7, ms=5.5, label=f"Strassen (near-2^k slope = {str_slope_pow2:.2f})")
    ax2.loglog(n_grid, ref_n3, ":", color="#666666", lw=1.3, label="O(n^3) reference")
    ax2.loglog(n_grid, ref_str, "-.", color="#7c98b6", lw=1.3, label="O(n^2.807) reference")
    ax2.set_title("Matrix Multiplication Scaling (Log-Log)")
    ax2.set_xlabel("Matrix Dimension n")
    ax2.set_ylabel("Mean Time (ms)")
    ax2.legend(loc="upper left", fontsize=8.8)

    plt.tight_layout()
    save_fig(fig, "fig2_matmul_comparison.png")


def plot_speedup_and_padding() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))

    ax1.axhline(1.0, color="#666666", linestyle="--", lw=1.2, label="Break-even (1.0x)")
    for p2 in [128, 256, 512, 1024]:
        ax1.axvline(p2, color="#aaaaaa", linestyle=":", lw=1.0)

    ax1.plot(n_vals, speedups, "o-", color="#1a1a1a", lw=1.7, ms=5.5, label="Speedup (Conv / Strassen)")
    y_min = min(float(speedups.min()), 1.0)
    y_max = max(float(speedups.max()), 1.0)
    y_pad = max(0.08, 0.12 * (y_max - y_min))
    ax1.set_ylim(max(0.0, y_min - y_pad), y_max + y_pad)
    ax1.set_xlim(max(0.0, float(n_vals.min()) * 0.5), float(n_vals.max()) * 1.06)
    ax1.set_title("Strassen Speedup vs. Matrix Size")
    ax1.set_xlabel("Matrix Dimension n (dotted lines = powers of 2)")
    ax1.set_ylabel("Speedup Ratio (T_conv / T_strassen)")
    ax1.legend(loc="lower right", fontsize=9)

    bucket_indices = [i for i, r in enumerate(rows) if int(r["n"]) in (384, 494, 512, 768, 1000)]
    labels = [f"n={rows[i]['n']}\n(P={rows[i]['padded_n']})" for i in bucket_indices]
    b_conv = [conv_ms[i] for i in bucket_indices]
    b_str = [str_ms[i] for i in bucket_indices]
    x_pos = np.arange(len(labels))
    w = 0.35

    b1 = ax2.bar(x_pos - w / 2, b_conv, width=w, color="#4a4a4a", label="Conventional")
    b2 = ax2.bar(x_pos + w / 2, b_str, width=w, color="#2b5c8f", label="Strassen")

    max_bar = max(b_conv + b_str) if (b_conv or b_str) else 1.0
    label_offset = max_bar * 0.015
    for bar in list(b1) + list(b2):
        h = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2, h + label_offset, f"{h:.0f}", ha="center", va="bottom", fontsize=8.5, color="#222222")

    split_candidates = [idx for idx, row_idx in enumerate(bucket_indices) if int(rows[row_idx]["padded_n"]) == 1024]
    if split_candidates and split_candidates[0] > 0:
        ax2.axvline(split_candidates[0] - 0.5, color="#888888", linestyle="--", lw=1.0)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(labels)
    ax2.set_ylim(0, max_bar * 1.15)
    ax2.set_title("Execution Time Within P=512 and P=1024 Buckets")
    ax2.set_ylabel("Mean Time (ms)")
    ax2.legend(loc="upper left", fontsize=9)

    plt.tight_layout()
    save_fig(fig, "fig3_strassen_padding_speedup.png")


def plot_all_algorithms() -> None:
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    ax.loglog(n_vals, conv_ms, "o-", color="#1a1a1a", lw=1.7, ms=5.5,
              label=f"Conventional MM (slope = {conv_slope:.2f})")
    ax.loglog(n_vals, str_ms, "s--", color="#2b5c8f", lw=1.7, ms=5.5,
              label=f"Strassen MM (near-2^k slope = {str_slope_pow2:.2f})")
    ax.loglog(n_vals, qs_us / 1000.0, "^-.", color="#555555", lw=1.7, ms=5.5,
              label=f"Quick Sort (slope = {qs_slope:.2f})")
    ax.loglog(n_vals, ms_us / 1000.0, "D:", color="#6b8cae", lw=1.7, ms=5.5,
              label=f"Merge Sort (slope = {ms_slope:.2f})")

    ax.set_title("All Four Algorithms on a Common Log-Log Scale")
    ax.set_xlabel("Matrix Dimension n")
    ax.set_ylabel("Mean Time (ms)")
    ax.legend(loc="upper left", fontsize=9)

    plt.tight_layout()
    save_fig(fig, "fig4_all_algorithms_overview.png")


def print_tables() -> None:
    print("=== Task 8: Multi-Size Experimental Results Table ===")
    header = (
        f"{'Dataset':<20} {'n':>4} {'P':>4} {'QS (us)':>9} {'MS (us)':>8} "
        f"{'Conv (ms)':>10} {'Str (ms)':>10} {'Conv/Str':>8} {'RelErr':>10} {'OK':>4}"
    )
    print(header)
    print("-" * len(header))
    for r in rows:
        ok = "PASS" if (r["sort_verified"] == "PASS" and r["mm_verified"] == "PASS") else "FAIL"
        print(
            f"{r['dataset']:<20} {int(r['n']):>4} {int(r['padded_n']):>4} "
            f"{float(r['qs_mean_us']):>9.2f} {float(r['ms_mean_us']):>8.2f} "
            f"{float(r['conv_mean_ms']):>10.3f} {float(r['strassen_mean_ms']):>10.3f} "
            f"{float(r['mm_speedup']):>7.2f}x {float(r['rel_frob_error']):>10.2e} {ok:>4}"
        )

    print("\n=== Task 9: Theoretical vs. Empirical Log-Log Slopes ===")
    print(f"  Quick Sort (all n)        : {qs_slope:.3f}  (worst-case theory: 2.000)")
    print(f"  Merge Sort (all n)        : {ms_slope:.3f}  (theory on [64,1000]: 1.182)")
    print(f"  Conventional MM (n>=118)  : {conv_slope:.3f}  (theory: 3.000)")
    print(f"  Strassen MM (all n>=118)  : {str_slope_all:.3f}  (theory: 2.807)")
    print(f"  Strassen MM (near 2^k)    : {str_slope_pow2:.3f}  (theory: 2.807)")


def main() -> None:
    plot_sorting()
    plot_matmul()
    plot_speedup_and_padding()
    plot_all_algorithms()

    print_tables()
    print(f"\nSaved 4 figures to {FIG_DIR} and {REPORT_FIG_DIR}")


if __name__ == "__main__":
    main()
