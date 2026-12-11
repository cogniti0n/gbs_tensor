# BS/GBS Using Tensor Networks

## Project Overview

This is a small part of a project conducted for 'Computation, Learning, and Physics, 2025 Spring'. The code is a crude implementation based on the two following papers.

- Cilluffo, D., Lorenzoni, N., & Plenio, M. B. (2023). Simulating Gaussian Boson Sampling with Tensor Networks in the Heisenberg picture. In arXiv [quant-ph]. arXiv. http://arxiv.org/abs/2305.11215
- Wu, Y.-H., Wang, L., & Tu, H.-H. (2020). Tensor network representations of parton wave functions. Physical Review Letters, 124(24), 246401.

The scalability of this code is not great, and moreover in small dimensions it's more beneficial to calculate the probability using the Hafnian (see resources such as StrawberryFields), so this implementation is more or less pedagogical. In future works, GPU acceleration may be able to help.

The project report is in `CLP_projectrep_jykim.pdf`.

## Installation

```bash
pip install -e ".[test]"
```

Requires Python ≥ 3.9 with NumPy and SciPy.

## Usage

```python
from scipy.stats import unitary_group
from gbs_tensor import loc_prop, gbs, bs

U = unitary_group.rvs(5)          # linear optical circuit
n_out = [2, 1, 0, 1, 2]           # output Fock pattern

# MPS of U^dagger |n_out>, compressed to bond dimension <= 24
HM, Sent = loc_prop(n_out, U, Dmax=24, method="dmrg")

p_gbs = gbs(HM, [1, 1j, 1, 1j, 1])   # squeezed-vacuum inputs
p_bs = bs(HM, [1, 1, 1, 1, 2])       # Fock-state input
```

`examples/benchmark.py` compares the relative error of the two propagation methods against the bond dimension. Run the tests with `pytest`.

## Description

- `gbs_tensor/tensor.py`: basic MPS routines (`contract`, `get_identity`, `svd_tr`, `canon_form`, `update_left`). These are Python ports of the MATLAB code by S.-S. B. Lee in https://github.com/ssblee/TensorNetworks2022. Leg indices are 0-based; MPS tensors use the `(left, right, physical)` leg order.
- `gbs_tensor/linear_optics.py`: BS/GBS probabilities.
  - `loc_prop` propagates an output Fock state backwards through the circuit (Heisenberg picture) by applying the creation-operator MPOs to the vacuum. `method="naive"` truncates by SVD after every MPO application; `method="dmrg"` compresses with a variational sweep after each `(b_mu^dagger)^{n_mu}`.
  - `bs` / `gbs` contract that MPS with a Fock-state or squeezed-vacuum product state.
  - `squeezed` gives the Fock coefficients of a single-mode squeezed vacuum.
- The DMRG-based method for calculating the MPO-MPS contraction is based on 1-site DMRG. This will get extended to 2-site DMRG in future works.

The original MATLAB implementation is available in the git history (before the Python port).
