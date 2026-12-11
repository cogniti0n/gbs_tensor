"""Generate the lossy-GBS sampler figures in ``figures/``.

Setup: squeezing r = 0.8 on every input mode, Fock cutoff 6, discarded weight
at most 1e-8 per SVD, Haar-random circuits (``scipy.stats.unitary_group``,
seeds 0..N_CIRCUITS-1). Uses the plotting style of ``make_figures.py``.

The shallow-circuit figures use random brickwork circuits
(``brickwork_circuit``) instead of Haar-random unitaries.

The simulation results behind each figure are cached in ``figures/data/*.npz``,
keyed by the sweep's parameters and a hash of the ``gbs_tensor`` source. A rerun
with nothing changed only redraws the figures (a few seconds). Changing a
parameter or the library recomputes just the affected sweeps. Note that cached
timings come from whichever machine produced them.

Usage::

    python examples/make_lossy_figures.py               # all figures
    python examples/make_lossy_figures.py --shallow     # shallow-circuit figures only
    python examples/make_lossy_figures.py --recompute   # ignore the cache
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import unitary_group  # noqa: E402

from gbs_tensor import (  # noqa: E402
    LossyGBSSampler,
    brickwork_circuit,
    gaussian_mps,
    gbs_hafnian_lossy,
    loss_decomposition,
)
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

# shallow (brickwork) circuits
L_SHALLOW = [8, 12, 16]
DEPTHS = [1, 2, 3, 4, 5, 6]
ETA_SHALLOW = 0.5
CUTOFF_SHALLOW = 5
N_SHALLOW_CIRCUITS = 5
N_SHALLOW_SAMPLES = 10
L_MAP = 12
ETA_MAP = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
N_MAP_CIRCUITS = 3

COLORS_L = {4: "#257de0", 5: "#f47230", 6: "#00b894"}  # categorical slots 1-3
COLORS_SHALLOW = {8: "#257de0", 12: "#f47230", 16: "#00b894"}  # categorical slots 1-3
# ordinal blue ramp (steps 250, 400, 550, 700): darker = less loss
COLORS_ETA = {1.0: "#0e3d7e", 0.7: "#1b64be", 0.4: "#338ced", 0.2: "#84b9f3"}

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "figures"
CACHE_DIR = OUT_DIR / "data"
RECOMPUTE = "--recompute" in sys.argv


def _source_hash() -> str:
    """Hash of the library source, so results are recomputed when the code changes."""
    h = hashlib.sha256()
    for path in sorted((ROOT / "gbs_tensor").glob("*.py")):
        h.update(path.read_bytes())
    return h.hexdigest()[:16]


def cached(name: str, params: dict, compute):
    """Return ``compute()`` (a dict of arrays), reusing ``figures/data/<name>.npz`` if still valid."""
    path = CACHE_DIR / f"{name}.npz"
    key = json.dumps({**params, "source": _source_hash()}, sort_keys=True)
    if path.exists() and not RECOMPUTE:
        with np.load(path, allow_pickle=False) as f:
            if str(f["_key"]) == key:
                print(f"{name}: using cached results")
                return {k: f[k] for k in f.files if k != "_key"}
        print(f"{name}: parameters or code changed, recomputing")
    t0 = time.perf_counter()
    data = compute()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, _key=np.array(key), **data)
    print(f"{name}: computed in {time.perf_counter() - t0:.0f} s, saved to {path.relative_to(ROOT)}")
    return data


def compute_sweep():
    """Max bond dimension and lossy time per sample, arrays of shape (L, circuit, eta)."""
    dims = np.zeros((len(L_LIST), N_CIRCUITS, len(ETA_LIST)))
    ms = np.full((len(L_LIST), N_CIRCUITS, len(ETA_LIST)), np.nan)
    for a, L in enumerate(L_LIST):
        z = np.full(L, R)
        for k in range(N_CIRCUITS):
            U = unitary_group.rvs(L, random_state=k)
            for j, eta in enumerate(ETA_LIST):
                S = LossyGBSSampler(U, z, eta, cutoff=CUTOFF, tol=TOL)
                dims[a, k, j] = max(S.info.bond_dims)
                if eta < 1:  # eta = 1 has no noise, so its per-sample cost is not comparable
                    t0 = time.perf_counter()
                    S.sample(N_TIMING_SAMPLES, rng=k)
                    ms[a, k, j] = (time.perf_counter() - t0) / N_TIMING_SAMPLES * 1e3
            print(f"L = {L}: circuit {k + 1}/{N_CIRCUITS} done")
    return {"dims": dims, "ms": ms}


def plot_bond_dims(dims, path):
    fig, ax = new_figure()
    x = np.array(ETA_LIST)
    for a, L in enumerate(L_LIST):
        q1, med, q3 = np.percentile(dims[a], [25, 50, 75], axis=0)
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
    for a, L in enumerate(L_LIST):
        med = np.nanmedian(ms[a][:, mask], axis=0)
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


def compute_entropy_profile():
    U = unitary_group.rvs(L_PROFILE, random_state=0)
    z = np.full(L_PROFILE, R)
    ent = [gaussian_mps(U, loss_decomposition(z, eta)[0], CUTOFF, tol=TOL)[1].entropies for eta in ETA_PROFILE]
    return {"entropies": np.array(ent)}


def plot_entropy_profile(entropies, path):
    fig, ax = new_figure()
    bonds = np.arange(1, L_PROFILE)
    for eta, ent in zip(ETA_PROFILE, entropies):
        ax.plot(bonds, ent, color=COLORS_ETA[eta], linewidth=2, marker="o", markersize=7,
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


def compute_validation():
    """Sampled counts and exact lossy-Hafnian probabilities of the frequent patterns."""
    U = unitary_group.rvs(L_VALID, random_state=0)
    z = np.full(L_VALID, R_VALID) * np.exp(1j * np.linspace(0, np.pi, L_VALID))
    S = LossyGBSSampler(U, z, ETA_VALID, cutoff=10)
    samples = S.sample(N_VALID, rng=0)
    patterns, counts = np.unique(samples, axis=0, return_counts=True)
    keep = counts >= 5
    patterns, counts = patterns[keep], counts[keep]
    p_exact = np.array([gbs_hafnian_lossy(U, z, n, ETA_VALID) for n in patterns])
    return {"patterns": patterns, "counts": counts, "p_exact": p_exact}


def plot_validation(patterns, counts, p_exact, path):
    """Empirical pattern frequencies vs. exact lossy-Hafnian probabilities."""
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


def compute_shallow_sweep():
    """Max bond dimension and time per sample of brickwork circuits, shape (L, circuit, depth)."""
    dims = np.zeros((len(L_SHALLOW), N_SHALLOW_CIRCUITS, len(DEPTHS)))
    ms = np.zeros((len(L_SHALLOW), N_SHALLOW_CIRCUITS, len(DEPTHS)))
    for a, L in enumerate(L_SHALLOW):
        z = np.full(L, R)
        for k in range(N_SHALLOW_CIRCUITS):
            for j, depth in enumerate(DEPTHS):
                S = LossyGBSSampler(brickwork_circuit(L, depth, rng=k), z, ETA_SHALLOW,
                                    cutoff=CUTOFF_SHALLOW, tol=TOL)
                dims[a, k, j] = max(S.info.bond_dims)
                t0 = time.perf_counter()
                S.sample(N_SHALLOW_SAMPLES, rng=k)
                ms[a, k, j] = (time.perf_counter() - t0) / N_SHALLOW_SAMPLES * 1e3
            print(f"shallow L = {L}: circuit {k + 1}/{N_SHALLOW_CIRCUITS} done")
    return {"dims": dims, "ms": ms}


def plot_shallow(dims, ms, path_dims, path_ms):
    x = np.array(DEPTHS)
    specs = [
        (dims, path_dims, r"Max bond dimension of $|\psi'\rangle$",
         f"Depth controls the MPS (brickwork circuits, $\\eta$ = {ETA_SHALLOW}, median and IQR over "
         f"{N_SHALLOW_CIRCUITS} circuits)"),
        (ms, path_ms, "Time per sample (ms)",
         f"Sampling cost vs. depth (brickwork, $\\eta$ = {ETA_SHALLOW}, median and IQR over "
         f"{N_SHALLOW_CIRCUITS} circuits)"),
    ]
    for data, path, ylabel, title in specs:
        fig, ax = new_figure()
        for a, L in enumerate(L_SHALLOW):
            q1, med, q3 = np.percentile(data[a], [25, 50, 75], axis=0)
            ax.fill_between(x, q1, q3, color=COLORS_SHALLOW[L], alpha=0.15, linewidth=0)
            ax.plot(x, med, color=COLORS_SHALLOW[L], linewidth=2, marker="o", markersize=5,
                    label=f"L = {L} modes")
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xlabel("Circuit depth (brickwork layers)")
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=10, loc="left")
        ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
        fig.tight_layout()
        fig.savefig(path, facecolor="white")
        plt.close(fig)


def compute_knob_map():
    """Median max bond dimension over (eta, depth) for L = L_MAP brickwork circuits."""
    z = np.full(L_MAP, R)
    grid = np.zeros((len(ETA_MAP), len(DEPTHS)))
    for i, eta in enumerate(ETA_MAP):
        z_pure = loss_decomposition(z, eta)[0]
        for j, depth in enumerate(DEPTHS):
            grid[i, j] = np.median([
                max(gaussian_mps(brickwork_circuit(L_MAP, depth, rng=k), z_pure, CUTOFF_SHALLOW, tol=TOL)[1].bond_dims)
                for k in range(N_MAP_CIRCUITS)
            ])
        print(f"map: eta = {eta} done")
    return {"grid": grid}


def plot_knob_map(grid, path):
    from matplotlib.colors import LinearSegmentedColormap, LogNorm

    # sequential blue ramp, steps 100 -> 700
    cmap = LinearSegmentedColormap.from_list(
        "blue_seq", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
    fig, ax = plt.subplots(figsize=(7, 4.4), dpi=150)
    fig.patch.set_facecolor("white")
    norm = LogNorm(vmin=grid.min(), vmax=grid.max())
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, norm=norm)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            dark = norm(grid[i, j]) > 0.55
            ax.text(j, i, f"{grid[i, j]:.0f}", ha="center", va="center", fontsize=8,
                    color="white" if dark else TEXT)
    ax.set_xticks(range(len(DEPTHS)))
    ax.set_xticklabels(DEPTHS)
    ax.set_yticks(range(len(ETA_MAP)))
    ax.set_yticklabels([f"{e:.1f}" for e in ETA_MAP])
    ax.set_xlabel("Circuit depth (brickwork layers)", color=TEXT)
    ax.set_ylabel(r"Transmission $\eta$", color=TEXT)
    ax.tick_params(colors=TEXT_2, labelcolor=TEXT_2, length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Max bond dimension (median)", color=TEXT)
    cb.ax.tick_params(colors=TEXT_2, labelcolor=TEXT_2)
    cb.outline.set_visible(False)
    ax.set_title(f"Two knobs: max bond dimension vs. depth and loss (L = {L_MAP}, median over "
                 f"{N_MAP_CIRCUITS} circuits)", fontsize=10, loc="left", color=TEXT)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def main():
    OUT_DIR.mkdir(exist_ok=True)
    only_shallow = "--shallow" in sys.argv
    if not only_shallow:
        v = cached("lossy_validation", dict(L=L_VALID, eta=ETA_VALID, r=R_VALID, n=N_VALID), compute_validation)
        plot_validation(v["patterns"], v["counts"], v["p_exact"], OUT_DIR / "lossy_validation.png")
        e = cached("lossy_entropy_profile", dict(L=L_PROFILE, etas=ETA_PROFILE, r=R, cutoff=CUTOFF, tol=TOL),
                   compute_entropy_profile)
        plot_entropy_profile(e["entropies"], OUT_DIR / "lossy_entropy_profile.png")
        sw = cached("lossy_sweep", dict(Ls=L_LIST, etas=ETA_LIST, circuits=N_CIRCUITS, samples=N_TIMING_SAMPLES,
                                        r=R, cutoff=CUTOFF, tol=TOL), compute_sweep)
        plot_bond_dims(sw["dims"], OUT_DIR / "lossy_bond_dim_vs_eta.png")
        plot_timing(sw["ms"], OUT_DIR / "lossy_time_per_sample.png")
    sh = cached("shallow_sweep", dict(Ls=L_SHALLOW, depths=DEPTHS, eta=ETA_SHALLOW, circuits=N_SHALLOW_CIRCUITS,
                                      samples=N_SHALLOW_SAMPLES, r=R, cutoff=CUTOFF_SHALLOW, tol=TOL),
                compute_shallow_sweep)
    plot_shallow(sh["dims"], sh["ms"], OUT_DIR / "shallow_bond_dim_vs_depth.png",
                 OUT_DIR / "shallow_time_per_sample.png")
    km = cached("shallow_knob_map", dict(L=L_MAP, depths=DEPTHS, etas=ETA_MAP, circuits=N_MAP_CIRCUITS, r=R,
                                         cutoff=CUTOFF_SHALLOW, tol=TOL), compute_knob_map)
    plot_knob_map(km["grid"], OUT_DIR / "shallow_knob_map.png")
    print(f"Figures saved to {OUT_DIR}")


if __name__ == "__main__":
    main()
