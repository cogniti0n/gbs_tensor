import itertools
from math import comb, lgamma, log

import numpy as np
import pytest
from scipy.stats import unitary_group

from gbs_tensor import (
    LossyGBSSampler,
    brickwork_circuit,
    circuit_unitary,
    gaussian_mps,
    gbs_hafnian,
    gbs_hafnian_lossy,
)
from gbs_tensor.lossy import givens_decomposition, loss_decomposition, mps_amplitude


def test_lossy_hafnian_reduces_to_pure():
    U = unitary_group.rvs(4, random_state=1)
    z = [0.5, 0.4j, 0.6, -0.3]
    for n in ([0, 0, 0, 0], [1, 1, 0, 0], [2, 1, 0, 1]):
        assert gbs_hafnian_lossy(U, z, n, 1.0) == pytest.approx(gbs_hafnian(U, z, n), rel=1e-10)


def test_lossy_hafnian_matches_binomial_thinning():
    r, eta = 0.7, 0.6
    t = np.tanh(r)
    p_pure = np.zeros(200)
    for m in range(100):
        p_pure[2 * m] = np.exp(2 * m * log(t) + lgamma(2 * m + 1) - m * log(4) - 2 * lgamma(m + 1)) / np.cosh(r)
    for k in range(5):
        thinned = sum(p_pure[n] * comb(n, k) * eta**k * (1 - eta) ** (n - k) for n in range(k, 200))
        assert gbs_hafnian_lossy(np.eye(1), [r], [k], eta) == pytest.approx(thinned, rel=1e-10)


def test_givens_decomposition_reconstructs_U():
    U = unitary_group.rvs(6, random_state=2)
    gates, phases = givens_decomposition(U)
    R = np.eye(6, dtype=complex)
    for i, u in gates:
        T = np.eye(6, dtype=complex)
        T[i:i + 2, i:i + 2] = u
        R = R @ T
    assert np.allclose(R @ np.diag(phases), U, atol=1e-12)


def test_loss_decomposition_limits():
    z = np.array([0.8, 0.5j])
    zp, s, _ = loss_decomposition(z, 1.0)
    assert np.allclose(zp, z) and np.allclose(s, 0)
    zp, s, _ = loss_decomposition(z, 0.0)
    assert np.allclose(zp, 0) and np.allclose(s, 0)
    zp, s, _ = loss_decomposition(z, 0.5)
    assert np.all(np.abs(zp) < np.abs(z)) and np.all(s > 0)


def test_gaussian_mps_matches_hafnian():
    U = unitary_group.rvs(4, random_state=3)
    z = np.array([0.5, 0.4j, 0.6 * np.exp(0.7j), -0.3])
    mps, info = gaussian_mps(U, z, cutoff=8)
    # patterns with at most `cutoff` photons in total are exact
    for n in ([0, 0, 0, 0], [1, 1, 0, 0], [2, 1, 0, 1], [0, 2, 2, 2]):
        p = abs(mps_amplitude(mps, n)) ** 2 * info.norm2
        assert p == pytest.approx(gbs_hafnian(U, z, n), rel=1e-9)


def test_lossy_mixture_matches_lossy_hafnian():
    """Average the trajectories over the noise with Gauss-Hermite quadrature."""
    L, eta = 2, 0.5
    U = unitary_group.rvs(L, random_state=5)
    z = np.array([0.6, 0.7 * np.exp(0.9j)])
    S = LossyGBSSampler(U, z, eta, cutoff=10, out_cutoff=14)
    x, w = np.polynomial.hermite.hermgauss(12)
    patterns = ([0, 0], [1, 0], [1, 1], [2, 1], [0, 3])
    acc = np.zeros(len(patterns))
    for idx in itertools.product(range(len(x)), repeat=L):
        t = np.sqrt(2) * S.noise_std * x[list(idx)]
        weight = np.prod(w[list(idx)]) / np.pi ** (L / 2)
        M = S.displaced_mps(U @ (S.noise_dir * t))
        for i, n in enumerate(patterns):
            acc[i] += weight * abs(mps_amplitude(M, n)) ** 2
    for n, p in zip(patterns, acc):
        assert p == pytest.approx(gbs_hafnian_lossy(U, z, n, eta), rel=1e-5)


@pytest.mark.parametrize("eta", [1.0, 0.5])
def test_sampler_mean_photon_numbers(eta):
    L = 3
    U = unitary_group.rvs(L, random_state=7)
    z = np.array([0.6, 0.5j, 0.7])
    S = LossyGBSSampler(U, z, eta, cutoff=10)
    samples = S.sample(1500, rng=0)
    expected = eta * (np.abs(U) ** 2) @ np.sinh(np.abs(z)) ** 2
    stderr = samples.std(0) / np.sqrt(len(samples))
    assert np.all(np.abs(samples.mean(0) - expected) < 4 * stderr)
    p0 = gbs_hafnian_lossy(U, z, [0] * L, eta)
    assert abs(np.mean(np.all(samples == 0, axis=1)) - p0) < 4 * np.sqrt(p0 * (1 - p0) / len(samples))


def test_loss_lowers_bond_dimension():
    U = unitary_group.rvs(6, random_state=11)
    z = np.full(6, 0.8)
    dims = [max(gaussian_mps(U, loss_decomposition(z, eta)[0], cutoff=6, tol=1e-8)[1].bond_dims)
            for eta in (1.0, 0.5, 0.2)]
    assert dims[0] > dims[1] > dims[2]


def test_brickwork_circuit_structure():
    L, depth = 6, 3
    gates = brickwork_circuit(L, depth, rng=0)
    assert len(gates) == 3 + 2 + 3  # bonds (0,2,4), (1,3), (0,2,4)
    U = circuit_unitary(gates, L)
    assert np.allclose(U @ U.conj().T, np.eye(L), atol=1e-12)
    # depth 1: only pairs (0,1), (2,3), (4,5) mix
    U1 = circuit_unitary(brickwork_circuit(L, 1, rng=0), L)
    assert np.allclose(U1[2:, :2], 0) and np.allclose(U1[:2, 2:], 0)


def test_gate_list_matches_unitary_and_hafnian():
    L = 5
    gates = brickwork_circuit(L, 3, rng=1)
    U = circuit_unitary(gates, L)
    z = np.array([0.5, 0.4j, 0.6, -0.3, 0.2 * np.exp(1j)])
    mps_g, info_g = gaussian_mps(gates, z, cutoff=8, tol=1e-16)  # no bond truncation
    mps_u, info_u = gaussian_mps(U, z, cutoff=8, tol=1e-16)
    for n in ([0, 0, 0, 0, 0], [1, 1, 0, 0, 0], [2, 1, 0, 1, 0], [0, 1, 1, 1, 1]):
        p_g = abs(mps_amplitude(mps_g, n)) ** 2 * info_g.norm2
        p_u = abs(mps_amplitude(mps_u, n)) ** 2 * info_u.norm2
        p_ref = gbs_hafnian(U, z, n)
        assert p_g == pytest.approx(p_ref, rel=1e-9)
        assert p_u == pytest.approx(p_ref, rel=1e-9)


def test_depth_controls_bond_dimension():
    L, cutoff = 8, 4
    z = np.full(L, 0.6)
    dims = {depth: max(gaussian_mps(brickwork_circuit(L, depth, rng=2), z, cutoff, tol=1e-8)[1].bond_dims)
            for depth in (1, 2, 6)}
    assert dims[1] <= cutoff + 1  # depth 1 only entangles disjoint pairs
    assert dims[1] < dims[2] < dims[6]


def test_sampler_accepts_gate_list():
    L, eta = 6, 0.5
    gates = brickwork_circuit(L, 2, rng=3)
    z = np.full(L, 0.6)
    S = LossyGBSSampler(gates, z, eta, cutoff=8)
    assert np.allclose(S.U, circuit_unitary(gates, L))
    samples = S.sample(1500, rng=0)
    expected = eta * (np.abs(S.U) ** 2) @ np.sinh(np.abs(z)) ** 2
    stderr = samples.std(0) / np.sqrt(len(samples))
    assert np.all(np.abs(samples.mean(0) - expected) < 4 * stderr)


def test_gate_out_of_range_raises():
    with pytest.raises(ValueError):
        gaussian_mps([(3, np.eye(2))], np.zeros(4), cutoff=2)
