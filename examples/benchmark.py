"""Relative error of the GBS probability vs. maximum bond dimension.

Mirrors the benchmark in the project report: L = 5 modes, squeezing
parameters [1, i, 1, i, 1], a random unitary circuit, and output pattern
|2, 1, 0, 1, 2>. The reference probability is the Hafnian baseline.
"""

import numpy as np
from scipy.stats import unitary_group

from gbs_tensor import gbs, gbs_hafnian, loc_prop

L = 5
U = unitary_group.rvs(L, random_state=0)
n_out = [2, 1, 0, 1, 2]  # total photon number must be even for squeezed vacuum
z_sq = [1, 1j, 1, 1j, 1]

p_exact = gbs_hafnian(U, z_sq, n_out)
print(f"Hafnian probability = {p_exact:.6e}\n")

print(f"{'Dmax':>5} {'naive rel. err':>16} {'DMRG rel. err':>16}")
for Dmax in [2, 4, 8, 12, 16, 20, 24, 32, 40]:
    errs = []
    for method in ("naive", "dmrg"):
        HM, Sent = loc_prop(n_out, U, Dmax, method=method)
        errs.append(abs(gbs(HM, z_sq) - p_exact) / p_exact)
    print(f"{Dmax:>5} {errs[0]:>16.3e} {errs[1]:>16.3e}")
