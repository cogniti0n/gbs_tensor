"""Loss as an entanglement knob for the lossy-GBS MPS sampler.

For one Haar-random circuit, build the MPS of the pure part |psi'> at several
transmissions eta and report its bond dimension, middle-bond entropy, build
time and sampling speed. Then check the sampled mean photon numbers against
the exact values.

    python examples/lossy_sampling.py
"""

import time

import numpy as np
from scipy.stats import unitary_group

from gbs_tensor import LossyGBSSampler

L, R, CUTOFF, TOL, N_SAMPLES = 6, 0.8, 6, 1e-8, 200

U = unitary_group.rvs(L, random_state=0)
z = np.full(L, R)

print(f"L = {L} modes, r = {R} on every input, Fock cutoff {CUTOFF}, SVD tol {TOL:g}")
print(f"{'eta':>5} {'r_pure':>7} {'max D':>6} {'S_mid':>6} {'kept':>9} "
      f"{'build [s]':>9} {'ms/sample':>9} {'<N> sampled':>12} {'<N> exact':>10}")
for eta in (1.0, 0.8, 0.6, 0.4, 0.2):
    t0 = time.perf_counter()
    S = LossyGBSSampler(U, z, eta, cutoff=CUTOFF, tol=TOL)
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    samples = S.sample(N_SAMPLES, rng=1)
    t_sample = (time.perf_counter() - t0) / N_SAMPLES
    n_exact = eta * L * np.sinh(R) ** 2
    info = S.info
    print(f"{eta:5.1f} {abs(S.z_pure[0]):7.3f} {max(info.bond_dims):6d} "
          f"{info.entropies[L // 2 - 1]:6.3f} {info.norm2:9.6f} {t_build:9.2f} "
          f"{1e3 * t_sample:9.2f} {samples.sum(1).mean():12.3f} {n_exact:10.3f}")
