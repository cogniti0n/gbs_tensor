"""Generate the benchmark figures in ``figures/``.

Setup (as in the project report): L = 5 modes, squeezed-vacuum inputs with
squeezing parameters [1, i, 1, i, 1], output pattern |2, 1, 0, 1, 2>.
Errors and runtimes are aggregated over ``N_CIRCUITS`` Haar-random unitaries;
the reference probability is the Hafnian baseline (``gbs_hafnian``).

Usage::

    python examples/make_figures.py
"""

from __future__ import annotations

import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import unitary_group  # noqa: E402

from gbs_tensor import gbs, gbs_hafnian, loc_prop  # noqa: E402

L = 5
N_OUT = [2, 1, 0, 1, 2]
Z_SQ = [1, 1j, 1, 1j, 1]
N_CIRCUITS = 20
DMAX_LIST = [1, 2, 3, 4, 6, 8, 10, 12, 14, 16, 17, 18, 19, 20, 22, 24, 28, 32, 36, 38, 40, 44, 49]
DMAX_ENTROPY = 12
ERR_FLOOR = 1e-16  # relative errors below this (incl. exactly 0) are drawn here
# runtime vs. photon number (L = 5, no bond-dimension cap)
SCALING_PATTERNS = [[1, 0, 0, 0, 1], [1, 1, 0, 1, 1], [2, 1, 0, 1, 2], [2, 2, 0, 2, 2], [2, 2, 2, 2, 2]]
N_SCALING_CIRCUITS = 3

METHODS = {"naive": "Naive SVD truncation", "dmrg": "DMRG compression"}
COLORS = {"naive": "#257de0", "dmrg": "#f47230"}  # categorical slots 1, 2
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"

OUT_DIR = Path(__file__).resolve().parent.parent / "figures"


def style_axes(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_2)
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=TEXT_2, labelcolor=TEXT_2, width=0.8)
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.xaxis.label.set_color(TEXT)
    ax.yaxis.label.set_color(TEXT)
    ax.title.set_color(TEXT)


def new_figure():
    fig, ax = plt.subplots(figsize=(7, 4.4), dpi=150)
    fig.patch.set_facecolor("white")
    style_axes(ax)
    return fig, ax


def run_benchmark():
    errs = {m: np.zeros((N_CIRCUITS, len(DMAX_LIST))) for m in METHODS}
    times = {m: np.zeros((N_CIRCUITS, len(DMAX_LIST))) for m in METHODS}
    times["hafnian"] = np.zeros(N_CIRCUITS)
    for k in range(N_CIRCUITS):
        U = unitary_group.rvs(L, random_state=k)
        t0 = time.perf_counter()
        p_exact = gbs_hafnian(U, Z_SQ, N_OUT)
        times["hafnian"][k] = time.perf_counter() - t0
        for j, Dmax in enumerate(DMAX_LIST):
            for m in METHODS:
                t0 = time.perf_counter()
                p = gbs(loc_prop(N_OUT, U, Dmax, method=m)[0], Z_SQ)
                times[m][k, j] = time.perf_counter() - t0
                errs[m][k, j] = abs(p - p_exact) / p_exact
        print(f"circuit {k + 1}/{N_CIRCUITS} done")
    return errs, times


def plot_error(errs, path):
    fig, ax = new_figure()
    x = np.array(DMAX_LIST)
    for m, label in METHODS.items():
        e = np.maximum(errs[m], ERR_FLOOR)
        q1, med, q3 = np.percentile(e, [25, 50, 75], axis=0)
        ax.fill_between(x, q1, q3, color=COLORS[m], alpha=0.15, linewidth=0)
        ax.plot(x, med, color=COLORS[m], linewidth=2, marker="o", markersize=5, label=label)
    ax.set_yscale("log")
    ax.set_ylim(ERR_FLOOR / 3, None)
    ax.set_xlabel("Maximum bond dimension $D_{max}$")
    ax.set_ylabel("Relative error of GBS probability")
    ax.set_title(
        f"Truncation error vs. bond dimension (median and IQR over {N_CIRCUITS} random circuits)",
        fontsize=10, loc="left",
    )
    ax.legend(frameon=False, labelcolor=TEXT)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_runtime(times, path):
    fig, ax = new_figure()
    x = np.array(DMAX_LIST)
    for m, label in METHODS.items():
        med = np.median(times[m], axis=0) * 1e3
        ax.plot(x, med, color=COLORS[m], linewidth=2, marker="o", markersize=5, label=label)
    ax.axhline(np.median(times["hafnian"]) * 1e3, color=TEXT, linewidth=1.5, linestyle=(0, (4, 3)),
               label="Hafnian baseline")
    ax.set_yscale("log")
    ax.set_xlabel("Maximum bond dimension $D_{max}$")
    ax.set_ylabel("Time per probability (ms)")
    ax.set_title(f"Runtime vs. bond dimension (median over {N_CIRCUITS} random circuits)", fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT, loc="center right")
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_scaling(path):
    """Runtime of the exact (uncapped) TN propagation vs. the Hafnian baseline."""
    Ns = [sum(n) for n in SCALING_PATTERNS]
    times = {key: np.zeros((N_SCALING_CIRCUITS, len(Ns))) for key in ("hafnian", *METHODS)}
    for k in range(N_SCALING_CIRCUITS):
        U = unitary_group.rvs(L, random_state=k)
        for j, n_out in enumerate(SCALING_PATTERNS):
            t0 = time.perf_counter()
            p_ref = gbs_hafnian(U, Z_SQ, n_out)
            times["hafnian"][k, j] = time.perf_counter() - t0
            for m in METHODS:
                t0 = time.perf_counter()
                p = gbs(loc_prop(n_out, U, Dmax=10_000, method=m)[0], Z_SQ)
                times[m][k, j] = time.perf_counter() - t0
                assert abs(p - p_ref) <= 1e-8 * p_ref, (n_out, m, p, p_ref)
        print(f"scaling circuit {k + 1}/{N_SCALING_CIRCUITS} done")

    fig, ax = new_figure()
    for m, label in METHODS.items():
        ax.plot(Ns, np.median(times[m], axis=0) * 1e3, color=COLORS[m], linewidth=2, marker="o", markersize=5,
                label=f"{label} (no cap)")
    ax.plot(Ns, np.median(times["hafnian"], axis=0) * 1e3, color=TEXT, linewidth=1.5, linestyle=(0, (4, 3)),
            marker="o", markersize=5, label="Hafnian baseline")
    ax.set_yscale("log")
    ax.set_xticks(Ns)
    ax.set_xlabel("Total photon number $N$ (L = 5 modes)")
    ax.set_ylabel("Time per probability (ms)")
    ax.set_title(f"Exact GBS probability: runtime vs. photon number (median over {N_SCALING_CIRCUITS} circuits)",
                 fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_entropy(path):
    U = unitary_group.rvs(L, random_state=0)
    _, S_exact = loc_prop(N_OUT, U, Dmax=10_000)
    fig, ax = new_figure()
    steps = np.arange(1, len(S_exact) + 1)
    for m, label in METHODS.items():
        _, S = loc_prop(N_OUT, U, Dmax=DMAX_ENTROPY, method=m)
        ax.plot(np.arange(1, len(S) + 1), S, color=COLORS[m], linewidth=2, marker="o", markersize=7,
                label=f"{label} ($D_{{max}}$ = {DMAX_ENTROPY})", zorder=2)
    # exact reference drawn on top (dashed) so it stays visible where curves coincide
    ax.plot(steps, S_exact, color=TEXT, linewidth=1.5, linestyle=(0, (4, 3)),
            label="No truncation (exact)", zorder=3)
    ax.set_xticks(steps)
    ax.set_ylim(0, None)
    ax.set_xlabel("Creation-operator MPO application")
    ax.set_ylabel("Entanglement entropy at middle bond")
    ax.set_title("Entanglement growth during backward propagation (one random circuit)", fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def main():
    OUT_DIR.mkdir(exist_ok=True)
    errs, times = run_benchmark()
    plot_error(errs, OUT_DIR / "error_vs_dmax.png")
    plot_runtime(times, OUT_DIR / "runtime_vs_dmax.png")
    plot_entropy(OUT_DIR / "entropy_vs_step.png")
    plot_scaling(OUT_DIR / "runtime_vs_photons.png")
    print(f"Figures saved to {OUT_DIR}")


if __name__ == "__main__":
    main()
