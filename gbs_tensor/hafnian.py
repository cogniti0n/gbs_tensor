"""Hafnian baseline for Gaussian boson sampling probabilities.

For single-mode squeezed vacuum inputs ``S(z_j)|0>`` (``z_j = r_j e^{i phi_j}``)
sent through the circuit ``U`` (input mode ``nu`` -> output mode ``mu`` with
amplitude ``U[mu, nu]``), the output state is

    prod_j cosh(r_j)^{-1/2} exp(1/2 sum_{mu,mu'} B[mu, mu'] a_mu^dag a_mu'^dag) |0>,
    B = U diag(-e^{i phi_j} tanh r_j) U^T,

so the probability of the output Fock pattern ``n`` is

    p(n) = |Haf(B_n)|^2 / (prod_mu n_mu! * prod_j cosh r_j),

where ``B_n`` repeats row/column ``mu`` of ``B`` ``n_mu`` times
(Hamilton et al., PRL 119, 170501 (2017)). This is the same quantity that
:func:`gbs_tensor.gbs` evaluates with tensor networks, so it serves as an
exact, independent reference.
"""

from __future__ import annotations

from math import factorial

import numpy as np


def _power_trace_coeff(C: np.ndarray, m: int) -> complex:
    """Coefficient of ``eta^m`` in ``exp(sum_{j=1}^m tr(C^j) eta^j / (2j))``."""
    # power traces by repeated multiplication (more robust than eigenvalues,
    # since C is generally not normal)
    g = np.zeros(m + 1, dtype=complex)
    P = np.eye(C.shape[0], dtype=complex)
    for j in range(1, m + 1):
        P = P @ C
        g[j] = np.trace(P) / (2 * j)
    # e = exp(g) as a power series: k e_k = sum_{j=1}^k j g_j e_{k-j}
    e = np.zeros(m + 1, dtype=complex)
    e[0] = 1
    for k in range(1, m + 1):
        e[k] = sum(j * g[j] * e[k - j] for j in range(1, k + 1)) / k
    return e[m]


def hafnian(A) -> complex:
    """Hafnian of a symmetric matrix.

    Uses the power-trace formula of Björklund, Gupt and Quesada
    (ACM J. Exp. Algorithmics 24, 1.11 (2019)), with cost ``O(n^3 2^(n/2))``
    for an ``n x n`` matrix::

        haf(A) = sum_{Z subset of [n/2]} (-1)^{n/2 - |Z|} f((A X)_Z),

    where ``X`` swaps the two indices of each pair ``(2k, 2k+1)`` and ``(.)_Z``
    keeps the rows/columns of the pairs in ``Z``.
    """
    A = np.asarray(A, dtype=complex)
    n = A.shape[0]
    if A.shape != (n, n):
        raise ValueError("A must be a square matrix.")
    if n == 0:
        return 1.0 + 0j
    if n % 2 == 1:
        return 0j
    m = n // 2
    # A X: swap columns 2k <-> 2k+1
    perm = np.arange(n).reshape(m, 2)[:, ::-1].ravel()
    AX = A[:, perm]
    total = 0j
    for mask in range(1, 1 << m):
        pairs = [k for k in range(m) if (mask >> k) & 1]
        idx = np.array([[2 * k, 2 * k + 1] for k in pairs]).ravel()
        sign = (-1) ** (m - len(pairs))
        total += sign * _power_trace_coeff(AX[np.ix_(idx, idx)], m)
    return total


def hafnian_brute_force(A) -> complex:
    """Hafnian by direct expansion over perfect matchings, ``O((n-1)!!)``.

    Only meant for testing small matrices.
    """
    A = np.asarray(A, dtype=complex)
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0j
    if n % 2 == 1:
        return 0j
    rest = np.arange(1, n)
    total = 0j
    for j in range(1, n):
        keep = rest[rest != j]
        total += A[0, j] * hafnian_brute_force(A[np.ix_(keep, keep)])
    return total


def gbs_hafnian(U, z_sq, n_out) -> float:
    """Probability of output pattern ``n_out`` for squeezed vacuum inputs.

    Parameters
    ----------
    U : (L, L) unitary ndarray
        Linear optical circuit (same convention as :func:`gbs_tensor.loc_prop`).
    z_sq : sequence of complex, length L
        Squeezing parameters of the input modes.
    n_out : sequence of int, length L
        Output photon pattern.
    """
    U = np.asarray(U)
    z_sq = np.asarray(z_sq, dtype=complex)
    n_out = np.asarray(n_out, dtype=int)
    r = np.abs(z_sq)
    phase = np.where(r > 0, z_sq / np.where(r > 0, r, 1), 1)
    B = U @ np.diag(-phase * np.tanh(r)) @ U.T
    idx = np.repeat(np.arange(n_out.size), n_out)
    haf = hafnian(B[np.ix_(idx, idx)])
    norm = np.prod([factorial(k) for k in n_out]) * np.prod(np.cosh(r))
    return float(abs(haf) ** 2 / norm)


def gbs_covariance(U, z_sq, eta: float = 1.0):
    """Complex covariance matrix of lossy GBS output, in the ``(a, a^dag)`` basis.

    Squeezed vacua ``S(z_j)|0>`` pass through uniform loss (transmission
    ``eta``) and the circuit ``U``. Uniform loss commutes with ``U``, so it does
    not matter on which side of the circuit it acts. With
    ``N_ij = <a_i^dag a_j>`` and ``M_ij = <a_i a_j>``, the matrix is

        sigma = [[N^T + I/2, M], [M^*, N + I/2]],

    so the vacuum has ``sigma = I/2``.
    """
    U = np.asarray(U, dtype=complex)
    z_sq = np.asarray(z_sq, dtype=complex)
    r = np.abs(z_sq)
    phase = np.where(r > 0, z_sq / np.where(r > 0, r, 1), 1)
    N_in = np.diag(eta * np.sinh(r) ** 2)
    M_in = np.diag(-eta * phase * np.sinh(r) * np.cosh(r))
    N = U.conj() @ N_in @ U.T
    M = U @ M_in @ U.T
    L = U.shape[0]
    eye = np.eye(L) / 2
    return np.block([[N.T + eye, M], [M.conj(), N + eye]])


def gbs_hafnian_lossy(U, z_sq, n_out, eta: float = 1.0) -> float:
    """Probability of ``n_out`` for lossy GBS with uniform transmission ``eta``.

    Uses the mixed-state formula (Kruse et al., PRA 100, 032326 (2019))

        p(n) = Haf(A_n) / (prod_mu n_mu! * sqrt(det sigma_Q)),
        sigma_Q = sigma + I/2,   A = X (I - sigma_Q^{-1}),

    where ``X`` swaps the ``a`` and ``a^dag`` blocks and ``A_n`` repeats rows and
    columns ``mu`` and ``mu + L`` ``n_mu`` times. For ``eta = 1`` this reduces to
    :func:`gbs_hafnian`.
    """
    U = np.asarray(U)
    n_out = np.asarray(n_out, dtype=int)
    L = U.shape[0]
    sigma = gbs_covariance(U, z_sq, eta)
    sigma_Q = sigma + np.eye(2 * L) / 2
    X = np.block([[np.zeros((L, L)), np.eye(L)], [np.eye(L), np.zeros((L, L))]])
    A = X @ (np.eye(2 * L) - np.linalg.inv(sigma_Q))
    idx = np.repeat(np.arange(L), n_out)
    idx = np.concatenate([idx, idx + L])
    haf = hafnian(A[np.ix_(idx, idx)])
    norm = np.prod([factorial(k) for k in n_out]) * np.sqrt(np.linalg.det(sigma_Q).real)
    return float(haf.real / norm)
