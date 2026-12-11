"""(Gaussian) boson sampling probabilities with matrix product states.

The output Fock state ``|n>`` is propagated *backwards* through the linear
optical circuit ``U`` (Heisenberg picture), giving the MPS of
``U^dagger |n>``, built by applying the creation-operator MPOs

    b_mu^dagger = sum_nu conj(U[mu, nu]) a_nu^dagger

``n_mu`` times each to the vacuum. The probability of observing ``|n>`` for
an input state ``|psi>`` is then ``|<psi | U^dagger n>|^2``.

Python port of ``LOCProp.m``, ``BS.m``, ``GBS.m`` and ``squeezed.m``.
"""

from __future__ import annotations

import time
from math import factorial

import numpy as np

from .tensor import canon_form, svd_tr, update_left

_PROP_TYPES = ("naive", "dmrg")


def loc_prop(n_fock, U, Dmax: int, method: str = "naive", n_sweep: int = 4, verbose: bool = False):
    """Propagate the Fock state ``n_fock`` backwards through the circuit ``U``.

    Parameters
    ----------
    n_fock : sequence of int, length L
        Photon numbers of the (output) Fock state.
    U : (L, L) unitary ndarray
        Linear optical circuit.
    Dmax : int
        Maximum MPS bond dimension.
    method : {"naive", "dmrg"}
        ``"naive"`` truncates by SVD after every MPO application.
        ``"dmrg"`` applies ``(b_mu^dagger)^{n_mu}`` exactly (up to numerical
        noise) and then compresses with a variational one-site sweep.
    n_sweep : int
        Number of variational sweeps per creation operator (``"dmrg"`` only).
    verbose : bool
        Print the elapsed time.

    Returns
    -------
    HM : list of ndarray
        Normalised MPS of ``U^dagger |n>``. Each site tensor has legs
        ``(left, right, physical)`` with local dimension ``N + 1``, where
        ``N = sum(n_fock)``.
    Sent : ndarray
        Von Neumann entanglement entropy at the middle bond after each MPO
        application (zero entries are dropped).
    """
    n_fock = np.asarray(n_fock, dtype=int)
    U = np.asarray(U)
    if U.ndim != 2 or U.shape[0] != U.shape[1]:
        raise ValueError("U needs to be a square matrix.")
    if np.linalg.norm(U @ U.conj().T - np.eye(U.shape[0])) > 1e-3:
        raise ValueError("U needs to be unitary.")
    if n_fock.size != U.shape[0]:
        raise ValueError("The shapes of n_fock and U must match.")
    method = method.lower()
    if method == "naiive":  # spelling used in the original MATLAB code
        method = "naive"
    if method not in _PROP_TYPES:
        raise ValueError(f"method needs to be one of {_PROP_TYPES}.")

    t_start = time.perf_counter()
    if method == "naive":
        HM, Sent = _prop_naive(n_fock, U, Dmax)
    else:
        HM, Sent = _prop_dmrg(n_fock, U, Dmax, n_sweep)
    if verbose:
        label = "Naive" if method == "naive" else "DMRG"
        print(f"{label} unitary propagation finished | total time = {time.perf_counter() - t_start:6.3f}")
    return HM, Sent


def _vacuum_mps(L: int, d: int) -> list:
    Mloc = np.zeros((1, 1, d), dtype=complex)
    Mloc[0, 0, 0] = 1
    return [Mloc.copy() for _ in range(L)]


def _creation_mpo(U, mu: int, N: int) -> list:
    """MPO of ``b_mu^dagger = sum_nu conj(U[mu, nu]) a_nu^dagger``.

    Site tensors have legs ``(out, in, left, right)``; the bulk tensor is

        W[:, :, 0, 0] = W[:, :, 1, 1] = I,   W[:, :, 1, 0] = conj(U[mu, nu]) a^dagger,

    with the left boundary fixed to index 1 and the right boundary to 0.
    """
    L = U.shape[0]
    d = N + 1
    I = np.eye(d)
    adag = np.diag(np.sqrt(np.arange(1, d)), -1)  # creation operator
    Ws = []
    for nu in range(L):
        W = np.zeros((d, d, 2, 2), dtype=complex)
        W[:, :, 0, 0] = I
        W[:, :, 1, 1] = I
        W[:, :, 1, 0] = np.conj(U[mu, nu]) * adag
        Ws.append(W)
    Ws[0] = Ws[0][:, :, 1:, :]
    Ws[-1] = Ws[-1][:, :, :, :1]
    return Ws


def _apply_mpo(Ws: list, M: list) -> list:
    """Exact MPO-MPS product; bond dimensions multiply."""
    out = []
    for W, A in zip(Ws, M):
        T = np.einsum("pqab,ijq->aibjp", W, A)
        Da, Di, Db, Dj, d = T.shape
        out.append(T.reshape(Da * Di, Db * Dj, d))
    return out


def _middle_entropy(M: list) -> float:
    _, S, _ = canon_form(M, len(M) // 2)
    p = S**2
    p = p[p > 0]
    return float(-np.sum(p * np.log(p)))


def _prop_naive(n_fock, U, Dmax):
    L = n_fock.size
    N = int(n_fock.sum())
    M = _vacuum_mps(L, N + 1)
    Sent = []
    for mu in range(L):
        Ws = _creation_mpo(U, mu, N)
        for _ in range(n_fock[mu]):
            M = _apply_mpo(Ws, M)
            # truncate (and normalise) by bringing into left-canonical form
            M, _, _ = canon_form(M, L, Dmax)
            Sent.append(_middle_entropy(M))
    Sent = np.array(Sent)
    return M, Sent[np.abs(Sent) > np.finfo(float).eps]


def _prop_dmrg(n_fock, U, Dmax, n_sweep):
    L = n_fock.size
    N = int(n_fock.sum())
    Mprev = _vacuum_mps(L, N + 1)
    Sent = []
    for mu in range(L):
        Ws = _creation_mpo(U, mu, N)
        # apply (b_mu^dagger)^{n_mu} without truncation by bond dimension
        for _ in range(n_fock[mu]):
            Mprev = _apply_mpo(Ws, Mprev)
            Mprev, _, _ = canon_form(Mprev, L)
            Sent.append(_middle_entropy(Mprev))

        # variational compression of Mprev into Mnew (bond dim <= Dmax)
        Mnew = list(Mprev)
        for _ in range(n_sweep):
            # right environments <Mnew|Mprev> for sites it+1, ..., L-1
            Fright = [None] * L
            Fright[-1] = np.ones((1, 1))
            for it in range(L - 2, -1, -1):
                Fright[it] = np.einsum("ab,cap,dbp->cd", Fright[it + 1], np.conj(Mnew[it + 1]), Mprev[it + 1])
            Fleft = np.ones((1, 1))
            for it in range(L):
                if it > 0:
                    Fleft = update_left(Fleft, Mnew[it - 1], Mprev[it - 1])
                # F legs: (left, phys, right)
                F = np.einsum("ab,bcp,dc->apd", Fleft, Mprev[it], Fright[it])
                F = F / np.linalg.norm(F)
                Uf, S, Vd, _ = svd_tr(F, [0, 1], Dmax)
                Mnew[it] = np.transpose(Uf, (0, 2, 1))
                SVd = S[:, None] * Vd
                if it < L - 1:
                    Mnew[it + 1] = np.tensordot(SVd, Mnew[it + 1], axes=(1, 0))
                else:
                    # only the phase factor Vd survives at the last site
                    Mnew[it] = np.tensordot(Mnew[it], Vd, axes=(1, 0)).transpose(0, 2, 1)
        Mprev = Mnew
    Sent = np.array(Sent)
    return Mprev, Sent[np.abs(Sent) > np.finfo(float).eps]


def squeezed(z: complex, N: int) -> np.ndarray:
    """Fock-basis coefficients of the single-mode squeezed vacuum ``S(z)|0>``.

    ``S(z) = exp((conj(z) a^2 - z a^dagger^2) / 2)``, ``z = r e^{i phi}``:

        S(z)|0> = (1/sqrt(cosh r)) sum_n (-e^{i phi} tanh r)^n sqrt((2n)!) / (2^n n!) |2n>

    Returns the coefficients of ``|0>, |1>, ..., |N>``.
    """
    r = abs(z)
    state = np.zeros(N + 1, dtype=complex)
    if r == 0:
        state[0] = 1
        return state
    a = -0.5 * (z / r) * np.tanh(r)
    for n in range(N // 2 + 1):
        state[2 * n] = a**n * np.sqrt(float(factorial(2 * n))) / factorial(n)
    return state / np.sqrt(np.cosh(r))


def _overlap(Mg: list, HM: list) -> complex:
    H = None
    for A, B in zip(Mg, HM):
        H = update_left(H, A, B)
    return complex(np.squeeze(H))


def bs(HM: list, n_in, N: int | None = None, verbose: bool = False) -> float:
    """Boson sampling probability for the Fock input ``n_in``.

    ``HM`` is the MPS from :func:`loc_prop` for the output pattern of
    interest; ``N + 1`` is its local dimension (inferred if omitted).
    """
    t_start = time.perf_counter()
    n_in = np.asarray(n_in, dtype=int)
    d = HM[0].shape[2] if N is None else N + 1
    Mg = []
    for n in n_in:
        Mloc = np.zeros((1, 1, d), dtype=complex)
        if n < d:
            Mloc[0, 0, n] = 1
        Mg.append(Mloc)
    prob = abs(_overlap(Mg, HM)) ** 2
    if verbose:
        print(f"Boson sampling probability calculated | total time = {time.perf_counter() - t_start:6.3f}")
    return prob


def gbs(HM: list, z_sq, N: int | None = None, verbose: bool = False) -> float:
    """Gaussian boson sampling probability for squeezed-vacuum inputs.

    ``z_sq`` are the complex squeezing parameters of each mode. ``HM`` is the
    MPS from :func:`loc_prop` for the output pattern of interest; ``N + 1``
    is its local dimension (inferred if omitted).
    """
    t_start = time.perf_counter()
    d = HM[0].shape[2] if N is None else N + 1
    Mg = [squeezed(z, d - 1).reshape(1, 1, d) for z in z_sq]
    prob = abs(_overlap(Mg, HM)) ** 2
    if verbose:
        print(f"Gaussian boson sampling probability calculated | total time = {time.perf_counter() - t_start:6.3f}")
    return prob
