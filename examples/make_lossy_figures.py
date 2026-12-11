"""Generate the lossy-GBS sampler figures in ``figures/``.

Setup: squeezing r = 0.8 on every input mode, Fock cutoff 6, discarded weight
at most 1e-8 per SVD, Haar-random circuits (``scipy.stats.unitary_group``,
seeds 0..N_CIRCUITS-1). Uses the plotting style of ``make_figures.py``.

Usage::

    python examples/make_lossy_figures.py
"""

from __future__ import annotations

import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import unitary_group  # noqa: E402

from gbs_tensor import LossyGBSSampler, gaussian_mps, gbs_hafnian_lossy, loss_decomposition  # noqa: E402
from make_figures import GRID, TEXT, TEXT_2, new_figure  # noqa: E402

R, CUTOFF, TOL = 0.8, 6, 1e-8
L_LIST = [4, 5, 6]
ETA_LIST = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]
N_CIRCUITS = 8
N_TIMING_SAMPLES = 30
# entropy profile: one circuit, a few transmissions
L_PROFILE = 6
ETA_PROFILE = [1.0, 0.7, 0.4, 0.2]
# sampler validation
L_VALID, ETA_VALID, R_VALID, N_VALID = 4, 0.5, 0.7, 20_000

COLORS_L = {4: "#257de0", 5: "#f47230", 6: "#00b894"}  # categorical slots 1-3
# ordinal blue ramp (steps 250, 400, 550, 700): darker = less loss
COLORS_ETA = {1.0: "#0e3d7e", 0.7: "#1b64be", 0.4: "#338ced", 0.2: "#84b9f3"}

OUT_DIR = Path(__file__).resolve().parent.parent / "figures"


def run_sweep():
    """Max bond dimension and lossy time per sample over (L, circuit, eta)."""
    dims = {L: np.zeros((N_CIRCUITS, len(ETA_LIST))) for L in L_LIST}
    ms = {L: np.full((N_CIRCUITS, len(ETA_LIST)), np.nan) for L in L_LIST}
    for L in L_LIST:
        z = np.full(L, R)
        for k in range(N_CIRCUITS):
            U = unitary_group.rvs(L, random_state=k)
            for j, eta in enumerate(ETA_LIST):
                S = LossyGBSSampler(U, z, eta, cutoff=CUTOFF, tol=TOL)
                dims[L][k, j] = max(S.info.bond_dims)
                if eta < 1:  # eta = 1 has no noise, so its per-sample cost is not comparable
                    t0 = time.perf_counter()
                    S.sample(N_TIMING_SAMPLES, rng=k)
                    ms[L][k, j] = (time.perf_counter() - t0) / N_TIMING_SAMPLES * 1e3
            print(f"L = {L}: circuit {k + 1}/{N_CIRCUITS} done")
    return dims, ms


def plot_bond_dims(dims, path):
    fig, ax = new_figure()
    x = np.array(ETA_LIST)
    for L in L_LIST:
        q1, med, q3 = np.percentile(dims[L], [25, 50, 75], axis=0)
        ax.fill_between(x, q1, q3, color=COLORS_L[L], alpha=0.15, linewidth=0)
        ax.plot(x, med, color=COLORS_L[L], linewidth=2, marker="o", markersize=5, label=f"L = {L} modes")
    # largest bond any MPS of length 4 or 5 can have with local dimension d: d^2
    d = CUTOFF + 1
    ax.axhline(d**2, color=TEXT_2, linewidth=1, linestyle=(0, (1, 2)), zorder=1)
    ax.text(0.12, d**2 * 1.06, f"Fock-space limit for L = 4, 5 ($d^2$ = {d**2}, cutoff {CUTOFF})",
            color=TEXT_2, fontsize=9, va="bottom")
    ax.set_yscale("log")
    ax.set_xlabel(r"Transmission $\eta$")
    ax.set_ylabel(r"Max bond dimension of $|\psi'\rangle$")
    ax.set_title(f"Loss shrinks the MPS (median and IQR over {N_CIRCUITS} random circuits, r = {R})",
                 fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_timing(ms, path):
    fig, ax = new_figure()
    mask = np.array(ETA_LIST) < 1
    x = np.array(ETA_LIST)[mask]
    for L in L_LIST:
        med = np.nanmedian(ms[L][:, mask], axis=0)
        ax.plot(x, med, color=COLORS_L[L], linewidth=2, marker="o", markersize=5, label=f"L = {L} modes")
    ax.set_yscale("log")
    ax.set_xlabel(r"Transmission $\eta$")
    ax.set_ylabel("Time per sample (ms)")
    ax.set_title(f"Sampling cost vs. loss (median over {N_CIRCUITS} random circuits, {N_TIMING_SAMPLES} samples each)",
                 fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_entropy_profile(path):
    U = unitary_group.rvs(L_PROFILE, random_state=0)
    z = np.full(L_PROFILE, R)
    fig, ax = new_figure()
    bonds = np.arange(1, L_PROFILE)
    for eta in ETA_PROFILE:
        _, info = gaussian_mps(U, loss_decomposition(z, eta)[0], CUTOFF, tol=TOL)
        ax.plot(bonds, info.entropies, color=COLORS_ETA[eta], linewidth=2, marker="o", markersize=7,
                label=rf"$\eta$ = {eta:.1f}")
    ax.set_xticks(bonds)
    ax.set_xticklabels([f"{b} | {b + 1}" for b in bonds])
    ax.set_ylim(0, None)
    ax.set_xlabel("Bond (cut between modes)")
    ax.set_ylabel("Entanglement entropy")
    ax.set_title(rf"Entanglement of $|\psi'\rangle$ across the chain (one random circuit, L = {L_PROFILE})",
                 fontsize=10, loc="left")
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_validation(path):
    """Empirical pattern frequencies vs. exact lossy-Hafnian probabilities."""
    U = unitary_group.rvs(L_VALID, random_state=0)
    z = np.full(L_VALID, R_VALID) * np.exp(1j * np.linspace(0, np.pi, L_VALID))
    S = LossyGBSSampler(U, z, ETA_VALID, cutoff=10)
    samples = S.sample(N_VALID, rng=0)
    patterns, counts = np.unique(samples, axis=0, return_counts=True)
    keep = counts >= 5
    patterns, counts = patterns[keep], counts[keep]
    p_exact = np.array([gbs_hafnian_lossy(U, z, n, ETA_VALID) for n in patterns])
    freq = counts / N_VALID
    err = 1.96 * np.sqrt(p_exact * (1 - p_exact) / N_VALID)
    inside = np.mean(np.abs(freq - p_exact) <= err)
    print(f"validation: {len(patterns)} patterns, {inside:.0%} within the 95% binomial interval")

    fig, ax = new_figure()
    lo, hi = 5 / N_VALID / 2, 1.0
    ax.plot([lo, hi], [lo, hi], color=TEXT, linewidth=1.5, linestyle=(0, (4, 3)), label="Exact = sampled",
            zorder=1)
    ax.errorbar(p_exact, freq, yerr=err, fmt="o", color=COLORS_L[4], ecolor=COLORS_L[4], elinewidth=1,
                markersize=6, markeredgecolor="white", markeredgewidth=1,
                label="Sampled frequency (95% binomial interval)", zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Exact probability (lossy Hafnian)")
    ax.set_ylabel("Sampled frequency")
    ax.set_title(f"Sampler vs. exact: L = {L_VALID}, $\\eta$ = {ETA_VALID}, {N_VALID:,} samples, "
                 f"{len(patterns)} patterns seen at least 5 times", fontsize=10, loc="left")
    ax.text(0.98, 0.04, f"{inside:.0%} of patterns inside their 95% interval", transform=ax.transAxes,
            ha="right", va="bottom", color=TEXT_2, fontsize=9)
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def main():
    OUT_DIR.mkdir(exist_ok=True)
    plot_validation(OUT_DIR / "lossy_validation.png")
    plot_entropy_profile(OUT_DIR / "lossy_entropy_profile.png")
    dims, ms = run_sweep()
    plot_bond_dims(dims, OUT_DIR / "lossy_bond_dim_vs_eta.png")
    plot_timing(ms, OUT_DIR / "lossy_time_per_sample.png")
    print(f"Figures saved to {OUT_DIR}")


if __name__ == "__main__":
    main()
