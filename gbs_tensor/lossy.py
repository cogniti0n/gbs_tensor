"""Sampling lossy Gaussian boson sampling with a Schrödinger-picture MPS.

Setup: single-mode squeezed vacua ``S(z_j)|0>`` (``z_j = r_j e^{i phi_j}``),
uniform loss with transmission ``eta``, then the circuit ``U`` (input mode
``nu`` -> output mode ``mu`` with amplitude ``U[mu, nu]``, as everywhere in this
package), then photon counting. Uniform loss commutes with ``U``, so we put it
on the inputs.

Following Oh, Liu, Alexeev, Fefferman and Jiang (Nature Physics 2024), the
lossy squeezed state of each input is split into a *pure* squeezed state with
smaller squeezing ``r'_j`` plus classical Gaussian noise: in the quadrature
frame of mode ``j`` the lossy covariance (vacuum = 1) is

    eta * diag(x, 1/x) + (1 - eta) * I,              x = e^{-2 r_j}
  = diag(x', 1/x')  +  diag(0, w_j),                  x' = eta x + 1 - eta,

with ``w_j = eta/x + 1 - eta - 1/x' >= 0`` (Jensen). So the lossy input is an
average over random displacements ``D(alpha_j)`` applied to ``S(r'_j e^{i phi_j})|0>``
with ``alpha_j = i e^{i phi_j/2} t_j`` and ``t_j ~ N(0, w_j/4)``. Displacements
pass through a linear circuit without creating entanglement,
``U D(alpha) = D(U alpha) U``, so the output state is

    rho = E_alpha[ D(beta) |psi'><psi'| D(beta)^dag ],   beta = U alpha,
    |psi'> = U S(r') |0>.

Only the pure state ``|psi'>`` needs an MPS, and it is built once. Each sample
then draws ``alpha``, applies the single-site displacements ``D(beta_mu)`` and
samples the displaced MPS exactly, one mode at a time. Loss lowers ``r'`` and
with it the entanglement of ``|psi'>``, which is the knob that makes lossy GBS
cheaper for tensor networks.

``|psi'>`` is built by applying nearest-neighbour beam splitters as two-site
gates with SVD truncation (TEBD). A general ``U`` is first decomposed into a
triangle of them (Givens rotations, Reck-style). A shallow circuit can instead
be given directly as a list of gates (:func:`brickwork_circuit`), so its depth,
and with it the entanglement, stays under control. MPS site tensors use the package's ``(left, right,
physical)`` leg order.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import comb, lgamma

import numpy as np
from scipy.linalg import expm


# ---------------------------------------------------------------------------
# Loss as classical noise
# ---------------------------------------------------------------------------


def loss_decomposition(z_sq, eta: float):
    """Split lossy squeezed vacua into pure squeezing plus classical noise.

    Returns
    -------
    z_pure : ndarray of complex
        Reduced squeezing parameters ``r'_j e^{i phi_j}``.
    noise_std : ndarray of float
        Standard deviation of ``t_j`` (``alpha_j = noise_dir_j * t_j``).
    noise_dir : ndarray of complex
        Unit displacement direction ``i e^{i phi_j / 2}`` (antisqueezed quadrature).
    """
    if not 0.0 <= eta <= 1.0:
        raise ValueError("eta must lie in [0, 1].")
    z_sq = np.asarray(z_sq, dtype=complex)
    r = np.abs(z_sq)
    phi = np.angle(z_sq)
    x = np.exp(-2 * r)
    x_p = eta * x + 1 - eta
    r_p = -0.5 * np.log(x_p)
    # w = eta/x + 1 - eta - 1/x' = 4 eta (1 - eta) sinh(r)^2 / x', without cancellation
    std = np.sinh(r) * np.sqrt(eta * (1 - eta) / x_p)
    return r_p * np.exp(1j * phi), std, 1j * np.exp(0.5j * phi)


# ---------------------------------------------------------------------------
# Local Fock-space building blocks
# ---------------------------------------------------------------------------


def squeezed_amplitudes(z: complex, cutoff: int) -> np.ndarray:
    """Fock amplitudes ``<n|S(z)|0>`` for ``n = 0..cutoff`` (not renormalised)."""
    r, phi = abs(z), np.angle(z)
    c = np.zeros(cutoff + 1, dtype=complex)
    lam = -np.exp(1j * phi) * np.tanh(r)
    for m in range(cutoff // 2 + 1):
        # sqrt((2m)!) / (2^m m!), in logs to avoid overflow
        mag = np.exp(0.5 * lgamma(2 * m + 1) - m * np.log(2) - lgamma(m + 1))
        c[2 * m] = lam**m * mag
    return c / np.sqrt(np.cosh(r))


def displacement_matrix(beta: complex, dim_out: int, dim_in: int, pad: int = 30) -> np.ndarray:
    """``<p|D(beta)|m>`` for ``p < dim_out``, ``m < dim_in``.

    Computed as a matrix exponential in a larger space (``max(dim_out, dim_in) + pad``)
    and then cropped, so the cropped entries are accurate. :class:`Displacer`
    gives the same matrices faster when many are needed.
    """
    if beta == 0:
        return np.eye(dim_out, dim_in, dtype=complex)
    n = max(dim_out, dim_in) + pad
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    return expm(beta * a.T - np.conj(beta) * a)[:dim_out, :dim_in]


class Displacer:
    """Fast ``<p|D(beta)|m>`` from one eigendecomposition.

    ``D(beta) = R D(|beta|) R^dag`` with ``R = exp(i arg(beta) n)``, and
    ``D(|beta|) = exp(|beta| (a^dag - a))``, where ``i (a^dag - a)`` is Hermitian.
    """

    def __init__(self, dim_out: int, dim_in: int, pad: int = 30):
        self.dim_out, self.dim_in = dim_out, dim_in
        n = max(dim_out, dim_in) + pad
        a = np.diag(np.sqrt(np.arange(1, n)), 1)
        lam, V = np.linalg.eigh(1j * (a.T - a))
        self.lam = lam
        self.V_out = V[:dim_out]
        self.Vh_in = V[:dim_in].conj().T
        self.n_out = np.arange(dim_out)
        self.n_in = np.arange(dim_in)

    def __call__(self, beta: complex) -> np.ndarray:
        if beta == 0:
            return np.eye(self.dim_out, self.dim_in, dtype=complex)
        b, th = abs(beta), np.angle(beta)
        D = (self.V_out * np.exp(-1j * b * self.lam)) @ self.Vh_in
        return np.exp(1j * th * self.n_out)[:, None] * D * np.exp(-1j * th * self.n_in)[None, :]


def beam_splitter_gate(u: np.ndarray, d: int) -> np.ndarray:
    """Fock-space matrix of a two-mode linear optical element, truncated to ``d``.

    ``u`` is the 2x2 unitary with ``a_k^dag -> sum_l u[l, k] a_l^dag``. Returns
    ``G[p, q, m, n] = <p, q| G |m, n>``. Photon number is conserved, so entries
    only drop out when ``p`` or ``q`` would exceed ``d - 1``.
    """
    lf = np.array([lgamma(k + 1) for k in range(2 * d)])
    G = np.zeros((d, d, d, d), dtype=complex)
    for m in range(d):
        # (u00 x + u10 y)^m as coefficients of x^j
        pm = np.array([comb(m, j) * u[0, 0] ** j * u[1, 0] ** (m - j) for j in range(m + 1)])
        for n in range(d):
            pn = np.array([comb(n, j) * u[0, 1] ** j * u[1, 1] ** (n - j) for j in range(n + 1)])
            poly = np.convolve(pm, pn)  # coefficient of x^p y^(m+n-p)
            for p in range(min(m + n, d - 1) + 1):
                q = m + n - p
                if q < d:
                    G[p, q, m, n] = poly[p] * np.exp(0.5 * (lf[p] + lf[q] - lf[m] - lf[n]))
    return G


def givens_decomposition(U):
    """Write ``U = T_1 T_2 ... T_K diag(phases)`` with nearest-neighbour ``T_k``.

    Returns ``(gates, phases)``, where ``gates`` is a list of ``(i, u)``: the
    2x2 unitary ``u`` acting on modes ``(i, i + 1)``. To prepare ``U|in>``, apply
    the phases first and then ``gates`` in *reverse* order.
    """
    W = np.array(U, dtype=complex)
    L = W.shape[0]
    gates = []
    for j in range(L - 1):
        for i in range(L - 1, j, -1):
            a, b = W[i - 1, j], W[i, j]
            nrm = np.hypot(abs(a), abs(b))
            if nrm < 1e-300 or abs(b) < 1e-15:
                continue
            g = np.array([[np.conj(a), np.conj(b)], [-b, a]]) / nrm
            W[[i - 1, i], :] = g @ W[[i - 1, i], :]
            gates.append((i - 1, g.conj().T))
    return gates, np.diag(W).copy()


def circuit_unitary(gates, L: int) -> np.ndarray:
    """Mode transformation ``U`` of a list of nearest-neighbour gates.

    ``gates`` is a sequence of ``(i, u)`` in the order they act, each a 2x2
    unitary ``u`` on modes ``(i, i + 1)`` (``a_k^dag -> sum_l u[l, k] a_l^dag``).
    The result uses the package convention ``U[mu, nu]`` = amplitude for input
    mode ``nu`` -> output mode ``mu``.
    """
    U = np.eye(L, dtype=complex)
    for i, u in gates:
        U[i:i + 2, :] = np.asarray(u) @ U[i:i + 2, :]
    return U


def brickwork_circuit(L: int, depth: int, rng=None):
    """Random brickwork circuit: ``depth`` layers of Haar-random 2x2 unitaries.

    Layer ``t`` acts on the bonds ``(i, i + 1)`` with ``i = t mod 2, t mod 2 + 2, ...``.
    Gates within a layer commute; odd layers are listed right to left, so
    :func:`gaussian_mps` sweeps back and forth instead of jumping.
    Returns a gate list for :func:`gaussian_mps`, :class:`LossyGBSSampler`
    and :func:`circuit_unitary`.
    """
    from scipy.stats import unitary_group

    rng = np.random.default_rng(rng)
    gates = []
    for t in range(depth):
        layer = [(i, unitary_group.rvs(2, random_state=rng)) for i in range(t % 2, L - 1, 2)]
        gates.extend(layer if t % 2 == 0 else layer[::-1])
    return gates


def _is_gate_list(circuit) -> bool:
    if isinstance(circuit, np.ndarray):
        return False
    circuit = list(circuit)
    return len(circuit) == 0 or (isinstance(circuit[0], tuple) and len(circuit[0]) == 2
                                 and np.ndim(circuit[0][1]) == 2)


def _as_gates(circuit, L: int):
    """``(gates in application order, input phases, U)`` for a unitary or a gate list."""
    if _is_gate_list(circuit):
        gates = [(int(i), np.asarray(u, dtype=complex)) for i, u in circuit]
        for i, u in gates:
            if not 0 <= i < L - 1 or u.shape != (2, 2):
                raise ValueError(f"Gate on modes ({i}, {i + 1}) does not fit {L} modes.")
        return gates, np.ones(L, dtype=complex), circuit_unitary(gates, L)
    U = np.asarray(circuit, dtype=complex)
    if U.shape != (L, L):
        raise ValueError("The circuit unitary must be L x L, with L = len(z_sq).")
    gates, phases = givens_decomposition(U)
    return gates[::-1], phases, U


# ---------------------------------------------------------------------------
# MPS of the pure Gaussian part
# ---------------------------------------------------------------------------


@dataclass
class MPSInfo:
    """Diagnostics of :func:`gaussian_mps`."""

    norm2: float  # weight kept after Fock and bond truncation (1 = exact)
    bond_dims: list = field(default_factory=list)
    entropies: list = field(default_factory=list)  # von Neumann entropy at each bond


def _move_center(mps, c, target):
    while c < target:
        A = mps[c]
        l, r, p = A.shape
        Q, R = np.linalg.qr(A.transpose(0, 2, 1).reshape(l * p, r))
        mps[c] = Q.reshape(l, p, -1).transpose(0, 2, 1)
        mps[c + 1] = np.einsum("ab,bcp->acp", R, mps[c + 1])
        c += 1
    while c > target:
        A = mps[c]
        l, r, p = A.shape
        Q, R = np.linalg.qr(A.transpose(0, 2, 1).reshape(l, p * r).T)
        mps[c] = Q.T.reshape(-1, p, r).transpose(0, 2, 1)
        mps[c - 1] = np.einsum("abp,bc->acp", mps[c - 1], R.T)
        c -= 1
    return c


def _truncate(s, Dmax, tol):
    """Number of singular values to keep; discards at most ``tol`` of the weight."""
    w = s**2 / np.sum(s**2)
    tail = np.cumsum(w[::-1])[::-1]  # tail[k] = weight of s[k:]
    keep = max(1, int(np.sum(tail > tol)))
    if Dmax is not None:
        keep = min(keep, Dmax)
    return keep


def gaussian_mps(circuit, z_sq, cutoff: int, Dmax: int | None = None, tol: float = 1e-12):
    """MPS of ``U S(z)|0>`` with local Fock cutoff ``cutoff`` (dimension ``cutoff + 1``).

    Parameters
    ----------
    circuit : (L, L) unitary ndarray, or list of ``(i, u)`` gates
        A unitary is decomposed into a triangle of ``L(L-1)/2`` nearest-neighbour
        beam splitters (:func:`givens_decomposition`). A gate list (in the order
        the gates act, e.g. from :func:`brickwork_circuit`) is applied as given,
        so a shallow circuit keeps its low depth.
    z_sq : sequence of complex
        Squeezing parameters.
    cutoff : int
        Largest photon number kept per mode. Amplitudes of patterns with at
        most ``cutoff`` photons *in total* are exact up to bond truncation.
    Dmax : int, optional
        Bond dimension cap.
    tol : float
        Largest discarded weight per SVD.

    Returns
    -------
    mps : list of ndarray, normalised, legs ``(left, right, physical)``
    info : MPSInfo
    """
    z_sq = np.asarray(z_sq, dtype=complex)
    L = z_sq.size
    d = cutoff + 1
    gates, phases, _ = _as_gates(circuit, L)

    mps, norm2 = [], 1.0
    for j in range(L):
        c = squeezed_amplitudes(z_sq[j], cutoff) * phases[j] ** np.arange(d)
        nc = np.linalg.norm(c)
        norm2 *= nc**2
        mps.append((c / nc).reshape(1, 1, d))

    gate_cache = {}
    center = 0
    for i, u in gates:
        key = u.tobytes()
        if key not in gate_cache:
            gate_cache[key] = beam_splitter_gate(u, d)
        G = gate_cache[key]
        center = _move_center(mps, center, i)
        theta = np.einsum("abm,bcn->acmn", mps[i], mps[i + 1])
        theta = np.einsum("pqmn,acmn->apqc", G, theta)
        l, _, _, r = theta.shape
        X, s, Vh = np.linalg.svd(theta.reshape(l * d, d * r), full_matrices=False)
        keep = _truncate(s, Dmax, tol)
        norm2 *= np.sum(s[:keep] ** 2)  # state was normalised before the gate
        s = s[:keep] / np.sqrt(np.sum(s[:keep] ** 2))
        mps[i] = X[:, :keep].reshape(l, d, keep).transpose(0, 2, 1)
        mps[i + 1] = (s[:, None] * Vh[:keep]).reshape(keep, d, r).transpose(0, 2, 1)
        center = i + 1

    _move_center(mps, center, 0)
    info = MPSInfo(norm2=float(norm2))
    info.bond_dims, info.entropies = _schmidt_profile(mps)
    return mps, info


def _schmidt_profile(mps):
    """Bond dimensions and entropies; expects the orthogonality centre at site 0."""
    mps = [A.copy() for A in mps]
    dims, ents = [], []
    for k in range(len(mps) - 1):
        A = mps[k]
        l, r, p = A.shape
        X, s, Vh = np.linalg.svd(A.transpose(0, 2, 1).reshape(l * p, r), full_matrices=False)
        mps[k] = X.reshape(l, p, -1).transpose(0, 2, 1)
        mps[k + 1] = np.einsum("ab,bcp->acp", s[:, None] * Vh, mps[k + 1])
        w = s**2 / np.sum(s**2)
        w = w[w > 1e-300]
        dims.append(int(r))
        ents.append(float(-np.sum(w * np.log(w))))
    return dims, ents


def mps_amplitude(mps, n) -> complex:
    """``<n|psi>`` for an MPS with legs ``(left, right, physical)``."""
    v = np.ones(1, dtype=complex)
    for A, k in zip(mps, n):
        if k >= A.shape[2]:
            return 0j
        v = v @ A[:, :, k]
    return complex(v[0])


# ---------------------------------------------------------------------------
# Sampler
# ---------------------------------------------------------------------------


class LossyGBSSampler:
    """Exact sampler (up to truncation) for lossy GBS.

    Parameters
    ----------
    circuit : (L, L) unitary ndarray, or list of ``(i, u)`` gates
        See :func:`gaussian_mps`. The unitary is available as ``self.U``.
    z_sq : sequence of complex
        Input squeezing parameters.
    eta : float
        Uniform transmission, ``1`` = lossless.
    cutoff : int
        Fock cutoff of the pure part ``|psi'>``.
    out_cutoff : int, optional
        Fock cutoff of sampled outcomes after displacement (default
        ``cutoff + 4``). Outcomes above it are never drawn.
    Dmax, tol : bond truncation of ``|psi'>``, see :func:`gaussian_mps`.
    """

    def __init__(self, circuit, z_sq, eta: float, cutoff: int = 8, out_cutoff: int | None = None,
                 Dmax: int | None = None, tol: float = 1e-12):
        self.L = len(z_sq)
        self.U = _as_gates(circuit, self.L)[2]
        self.eta = eta
        self.z_pure, self.noise_std, self.noise_dir = loss_decomposition(z_sq, eta)
        self.mps, self.info = gaussian_mps(circuit, self.z_pure, cutoff, Dmax, tol)
        self.d = cutoff + 1
        self.d_out = (cutoff + 4 if out_cutoff is None else out_cutoff) + 1
        self._displace = Displacer(self.d_out, self.d)

    # -- one trajectory --------------------------------------------------
    def draw_displacement(self, rng) -> np.ndarray:
        """Random output displacement ``beta = U alpha`` of one trajectory."""
        alpha = self.noise_dir * self.noise_std * rng.standard_normal(self.L)
        return self.U @ alpha

    def displaced_mps(self, beta):
        """Site tensors of ``D(beta)|psi'>`` with local dimension ``d_out``."""
        return [np.einsum("pm,abm->abp", self._displace(b), A)
                for A, b in zip(self.mps, beta)]

    def trajectory_prob(self, beta, n) -> float:
        """``|<n| D(beta) |psi'>|^2`` (one term of the mixture)."""
        return abs(mps_amplitude(self.displaced_mps(beta), n)) ** 2

    @staticmethod
    def _environments(mps):
        """Right norm environments: ``env[k]`` contracts sites ``k..L-1`` with their conjugates."""
        L = len(mps)
        env = [None] * (L + 1)
        env[L] = np.ones((1, 1), dtype=complex)
        for k in range(L - 1, 0, -1):
            # two steps, O(D^3 d) instead of the O(D^4 d) of a single einsum
            T = np.einsum("abp,bc->acp", mps[k], env[k + 1])
            env[k] = np.einsum("acp,dcp->ad", T, mps[k].conj())
        return env

    @staticmethod
    def _sample_pure(mps, env, rng) -> np.ndarray:
        """Sequential exact sampling from an (unnormalised) MPS."""
        L = len(mps)
        v = np.ones(1, dtype=complex)
        out = np.zeros(L, dtype=int)
        for k in range(L):
            W = np.einsum("a,abp->pb", v, mps[k])  # (physical, right)
            p = np.einsum("pb,bc,pc->p", W, env[k + 1], W.conj()).real
            p = np.clip(p, 0, None)
            p /= p.sum()
            n = rng.choice(p.size, p=p)
            out[k] = n
            v = W[n] / np.linalg.norm(W[n])
        return out

    # -- public API ------------------------------------------------------
    def sample(self, n_samples: int, rng=None) -> np.ndarray:
        """Draw ``n_samples`` photon-count patterns, shape ``(n_samples, L)``."""
        rng = np.random.default_rng(rng)
        out = np.empty((n_samples, self.L), dtype=int)
        noiseless = not np.any(self.noise_std > 0)
        if noiseless:
            M = self.displaced_mps(np.zeros(self.L))
            env = self._environments(M)
        for s in range(n_samples):
            if not noiseless:
                M = self.displaced_mps(self.draw_displacement(rng))
                env = self._environments(M)
            out[s] = self._sample_pure(M, env, rng)
        return out
