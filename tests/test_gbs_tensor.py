import itertools
from functools import reduce
from math import factorial

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.stats import unitary_group

from gbs_tensor import bs, canon_form, gbs, gbs_hafnian, hafnian, loc_prop, squeezed
from gbs_tensor.hafnian import hafnian_brute_force


def mps_to_dense(M):
    psi = np.ones((1, 1))
    for A in M:
        psi = np.einsum("xa,abp->xpb", psi, A).reshape(-1, A.shape[1])
    return psi[:, 0]


def permanent(A):
    n = A.shape[0]
    if n == 0:
        return 1.0
    return sum(np.prod([A[i, s[i]] for i in range(n)]) for s in itertools.permutations(range(n)))


def bs_exact(U, n_out, n_in):
    """|<n_in| U^dagger |n_out>|^2 via the permanent formula."""
    rows = np.repeat(np.arange(len(n_out)), n_out)
    cols = np.repeat(np.arange(len(n_in)), n_in)
    norm = np.prod([factorial(k) for k in n_out]) * np.prod([factorial(k) for k in n_in])
    return abs(permanent(U[np.ix_(rows, cols)])) ** 2 / norm


def dense_backprop(U, n_out):
    """Dense vector of U^dagger |n_out> in the truncated Fock space."""
    L = len(n_out)
    d = sum(n_out) + 1
    adag = np.diag(np.sqrt(np.arange(1, d)), -1)
    I = np.eye(d)

    def local(op, k):
        return reduce(np.kron, [op if j == k else I for j in range(L)])

    psi = np.zeros(d**L, dtype=complex)
    psi[0] = 1
    for mu in range(L):
        bdag = sum(np.conj(U[mu, nu]) * local(adag, nu) for nu in range(L))
        for _ in range(n_out[mu]):
            psi = bdag @ psi
    return psi / np.linalg.norm(psi)


@pytest.fixture
def U3():
    return unitary_group.rvs(3, random_state=1234)


@pytest.mark.parametrize("method", ["naive", "dmrg"])
def test_bs_matches_permanent(U3, method):
    n_out = [1, 2, 1]
    HM, Sent = loc_prop(n_out, U3, Dmax=64, method=method)
    N = sum(n_out)
    for n_in in [(1, 2, 1), (2, 2, 0), (0, 0, 4), (1, 1, 2)]:
        assert bs(HM, n_in, N) == pytest.approx(bs_exact(U3, n_out, n_in), abs=1e-10)
    assert np.all(Sent > 0)


@pytest.mark.parametrize("method", ["naive", "dmrg"])
def test_backprop_state_matches_dense(U3, method):
    n_out = [2, 0, 2]
    HM, _ = loc_prop(n_out, U3, Dmax=64, method=method)
    psi = mps_to_dense(HM)
    ref = dense_backprop(U3, n_out)
    assert abs(np.vdot(ref, psi)) == pytest.approx(1.0, abs=1e-10)


@pytest.mark.parametrize("method", ["naive", "dmrg"])
def test_gbs_matches_dense(U3, method):
    n_out = [2, 1, 1]
    z = [1.0, 1j, 0.5]
    HM, _ = loc_prop(n_out, U3, Dmax=64, method=method)
    N = sum(n_out)
    sq = reduce(np.kron, [squeezed(zk, N) for zk in z])
    ref = abs(np.vdot(sq, dense_backprop(U3, n_out))) ** 2
    assert gbs(HM, z, N) == pytest.approx(ref, abs=1e-12)


def test_truncation_dmrg_beats_naive():
    L = 5
    U = unitary_group.rvs(L, random_state=0)
    n_out = [2, 1, 0, 1, 2]  # even total photon number (squeezed vacuum input)
    z = [1, 1j, 1, 1j, 1]
    exact = gbs(loc_prop(n_out, U, Dmax=10_000)[0], z)
    err = {m: abs(gbs(loc_prop(n_out, U, Dmax=24, method=m)[0], z) - exact) / exact for m in ("naive", "dmrg")}
    assert err["naive"] > 1e-2
    assert err["dmrg"] < 1e-10


def test_squeezed_matches_expm():
    z = 0.7 * np.exp(0.3j)
    dim = 80
    a = np.diag(np.sqrt(np.arange(1, dim)), 1)
    S = expm(0.5 * (np.conj(z) * a @ a - z * a.conj().T @ a.conj().T))
    ref = S[:, 0]
    N = 10
    assert np.allclose(squeezed(z, N), ref[: N + 1], atol=1e-10)
    assert np.allclose(squeezed(0, 3), [1, 0, 0, 0])


@pytest.mark.parametrize("id", [0, 2, 4])
def test_canon_form(id):
    rng = np.random.default_rng(0)
    dims = [1, 3, 5, 4, 1]
    M = [rng.normal(size=(dims[i], dims[i + 1], 2)) + 1j * rng.normal(size=(dims[i], dims[i + 1], 2)) for i in range(4)]
    psi = mps_to_dense(M)
    M2, S, _ = canon_form(M, id)
    psi2 = mps_to_dense(M2)
    if id in (0, len(M)):
        assert S[0] == pytest.approx(np.linalg.norm(psi))
        assert np.allclose(psi2, psi / np.linalg.norm(psi))
    else:
        assert np.linalg.norm(S) == pytest.approx(np.linalg.norm(psi))
    for A in M2[: max(id - 1, 0)]:  # left-canonical
        assert np.allclose(np.einsum("abp,acp->bc", A.conj(), A), np.eye(A.shape[1]))
    for A in M2[id + 1 :]:  # right-canonical
        assert np.allclose(np.einsum("abp,cbp->ac", A.conj(), A), np.eye(A.shape[0]))


@pytest.mark.parametrize("n", [0, 2, 4, 6, 8, 10])
def test_hafnian_matches_brute_force(n):
    rng = np.random.default_rng(n)
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    A = A + A.T
    assert hafnian(A) == pytest.approx(hafnian_brute_force(A), rel=1e-10)


def test_hafnian_known_values():
    assert hafnian(np.ones((6, 6))) == pytest.approx(15)  # 5!! perfect matchings
    assert hafnian(np.ones((5, 5))) == 0  # odd size


def test_gbs_hafnian_matches_dense(U3):
    n_out = [2, 1, 1]
    z = [1.0, 1j, 0.5]
    N = sum(n_out)
    sq = reduce(np.kron, [squeezed(zk, N) for zk in z])
    ref = abs(np.vdot(sq, dense_backprop(U3, n_out))) ** 2
    assert gbs_hafnian(U3, z, n_out) == pytest.approx(ref, rel=1e-10)
    assert gbs_hafnian(U3, z, [1, 1, 1]) == 0  # odd photon number


@pytest.mark.parametrize("seed", range(3))
def test_gbs_tn_matches_hafnian(seed):
    L = 5
    U = unitary_group.rvs(L, random_state=seed)
    z = [1, 1j, 1, 1j, 1]
    for n_out in ([2, 1, 0, 1, 2], [0, 2, 0, 0, 2], [1, 1, 1, 1, 0]):
        ref = gbs_hafnian(U, z, n_out)
        for method in ("naive", "dmrg"):
            HM, _ = loc_prop(n_out, U, Dmax=64, method=method)
            assert gbs(HM, z) == pytest.approx(ref, rel=1e-10)
