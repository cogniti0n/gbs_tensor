"""Basic tensor-network routines for MPS manipulation.

Python port of the MATLAB routines by S.-S. B. Lee
(https://github.com/ssblee/TensorNetworks2022): ``contract``,
``getIdentity``, ``svdTr``, ``canonForm`` and ``updateLeft``.

Conventions
-----------
* All leg indices are **0-based** (MATLAB used 1-based).
* MPS site tensors are rank-3 arrays with legs ordered
  ``(left, right, physical)``.
* Since NumPy keeps singleton dimensions, the explicit ``rank`` arguments of
  the MATLAB versions are not needed.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np


def contract(A, idA: Sequence[int], B, idB: Sequence[int], perm: Sequence[int] | None = None):
    """Contract legs ``idA`` of ``A`` with legs ``idB`` of ``B``.

    The result keeps the open legs of ``A`` (in order) followed by the open
    legs of ``B`` (in order), optionally permuted by ``perm``. Unlike the
    MATLAB version, no dummy singleton legs are added: contracting all legs
    gives a 0-d array.
    """
    A = np.asarray(A)
    B = np.asarray(B)
    idA = list(idA)
    idB = list(idB)
    if len(idA) != len(idB):
        raise ValueError("Different number of legs to contract for A and B.")
    for a, b in zip(idA, idB):
        if A.shape[a] != B.shape[b]:
            raise ValueError(
                f"Dimension mismatch: A leg {a} has size {A.shape[a]}, "
                f"B leg {b} has size {B.shape[b]}."
            )
    C = np.tensordot(A, B, axes=(idA, idB))
    if perm is not None:
        C = np.transpose(C, perm)
    return C


def get_identity(B, idB: int, C=None, idC: int | None = None, perm: Sequence[int] | None = None):
    """Identity tensor on the space of leg ``idB`` of ``B``.

    If ``C`` and ``idC`` are given, return the isometry fusing the leg
    ``idB`` of ``B`` and leg ``idC`` of ``C`` into a single leg, i.e. a rank-3
    tensor of shape ``(DB, DC, DB*DC)``.
    """
    DB = np.shape(B)[idB]
    if C is not None:
        DC = np.shape(C)[idC]
        A = np.eye(DB * DC).reshape(DB, DC, DB * DC)
    else:
        A = np.eye(DB)
    if perm is not None:
        A = np.transpose(A, perm)
    return A


def svd_tr(T, idU: Sequence[int], Nkeep: int | None = None, Skeep: float | None = None):
    """Truncated SVD of a tensor, ``T = U @ diag(S) @ Vd``.

    Parameters
    ----------
    T : ndarray
        Tensor to decompose.
    idU : sequence of int
        Legs of ``T`` that go to ``U``. The remaining legs go to ``Vd`` in
        their original order.
    Nkeep : int, optional
        Maximum number of singular values to keep (``None`` = no limit).
    Skeep : float, optional
        Minimum singular value to keep. ``None`` means ``10 * eps(S[0])``;
        use ``0`` for no truncation by magnitude.

    Returns
    -------
    U : ndarray
        Legs ``idU`` followed by the new bond leg.
    S : ndarray
        Kept singular values (1-d).
    Vd : ndarray
        New bond leg followed by the remaining legs of ``T``.
    dw : float
        Discarded weight (sum of squares of discarded singular values).
    """
    T = np.asarray(T)
    idU = list(idU)
    idV = [i for i in range(T.ndim) if i not in idU]
    szU = [T.shape[i] for i in idU]
    szV = [T.shape[i] for i in idV]

    T2 = np.transpose(T, idU + idV).reshape(int(np.prod(szU)), int(np.prod(szV)))
    U2, S2, Vd2 = np.linalg.svd(T2, full_matrices=False)

    if Nkeep is None:
        Nkeep = np.inf
    if Skeep is None and S2.size > 0:
        Skeep = 10 * np.spacing(S2[0])

    oks = S2 >= Skeep
    oks[int(min(S2.size, Nkeep)):] = False

    dw = float(np.sum(S2[~oks] ** 2))
    S = S2[oks]
    U = U2[:, oks].reshape(szU + [S.size])
    Vd = Vd2[oks, :].reshape([S.size] + szV)
    return U, S, Vd, dw


def canon_form(M: list, id: int, Nkeep: int | None = None, Skeep: float | None = None):
    """Bring an MPS into canonical form around bond ``id``.

    Tensors ``M[0], ..., M[id-1]`` become left-canonical and
    ``M[id], ..., M[L-1]`` right-canonical. ``id == 0`` gives a purely
    right-canonical MPS and ``id == L`` a purely left-canonical one. (Bond
    ``id`` sits between the 1-based sites ``id`` and ``id+1``, as in the
    MATLAB version.)

    Returns
    -------
    M : list of ndarray
        The canonicalised MPS (a new list; input tensors are not modified).
    S : ndarray
        Singular values at bond ``id`` if ``0 < id < L``; the norm of the
        MPS if ``id`` is ``0`` or ``L``. When ``id`` is ``0`` or ``L`` the
        norm is removed from the MPS, which thus becomes normalised.
    dw : ndarray
        Discarded weights at each of the ``L-1`` bonds.
    """
    M = list(M)
    L = len(M)
    if int(id) != id:
        raise ValueError("'id' needs to be a single integer.")
    if id < 0 or id > L:
        raise ValueError("'id' needs to be in range(0, len(M) + 1).")
    if M[0].shape[0] != 1:
        raise ValueError("The left leg of M[0] should be of size 1.")
    if M[-1].shape[1] != 1:
        raise ValueError("The right leg of M[-1] should be of size 1.")

    dw = np.zeros(max(L - 1, 0))

    # left part -> left-canonical
    for it in range(id - 1):
        U, S, Vd, dw[it] = svd_tr(M[it], [0, 2], Nkeep, Skeep)
        M[it] = np.transpose(U, (0, 2, 1))
        M[it + 1] = contract(S[:, None] * Vd, [1], M[it + 1], [0])

    # right part -> right-canonical
    for it in range(L - 1, id, -1):
        U, S, M[it], dw[it - 1] = svd_tr(M[it], [0], Nkeep, Skeep)
        M[it - 1] = contract(M[it - 1], [1], U * S[None, :], [0], perm=(0, 2, 1))

    if id == 0:  # purely right-canonical
        U, S, M[0], _ = svd_tr(M[0], [0], None, 0)
        # U is a single phase factor; absorb it into M[0]
        M[0] = contract(U, [1], M[0], [0])
    elif id == L:  # purely left-canonical
        U, S, Vd, _ = svd_tr(M[-1], [0, 2], None, 0)
        # Vd is a single phase factor; absorb it into M[-1]
        M[-1] = contract(U, [2], Vd, [0], perm=(0, 2, 1))
    else:  # bond-canonical
        T = contract(M[id - 1], [1], M[id], [0])
        U, S, M[id], dw[id - 1] = svd_tr(T, [0, 1], Nkeep, Skeep)
        M[id - 1] = np.transpose(U, (0, 2, 1))

    return M, S, dw


def update_left(Cleft, B, A, X=None):
    """Contract a left environment with the ket ``A``, the bra ``B^dagger``
    and an optional operator ``X`` on one site.

    Supported cases (``X`` legs: rank-2 ``(bottom, top)``, rank-3
    ``(bottom, top, right)``, rank-4 ``(bottom, top, left, right)``)::

        rank(Cleft), rank(X) in {(2,2), (3,2), (2,3), (3,3), (3,4)}

    ``Cleft=None`` stands for the identity (rank-2) and ``X=None`` for the
    identity operator. The output legs are ``(bra, ket[, operator])``. ``B``
    is passed as a ket tensor; its complex conjugate is taken internally.

    This uses ``einsum`` instead of the sequence of ``contract`` calls in the
    MATLAB version, but produces the same leg order.
    """
    B = np.conj(B)
    if X is None:
        if Cleft is None:
            return np.einsum("ijp,ikp->jk", B, A)
        Cleft = np.asarray(Cleft)
        if Cleft.ndim == 2:
            return np.einsum("ab,acp,bdp->cd", Cleft, B, A)
        if Cleft.ndim == 3:
            return np.einsum("abx,acp,bdp->cdx", Cleft, B, A)
        raise ValueError("Invalid rank of Cleft.")

    X = np.asarray(X)
    if Cleft is None:
        # identity environment (only valid when the left bonds of A, B are 1
        # or when they are to be traced as an identity)
        if X.ndim == 4:
            if X.shape[2] != 1:
                raise ValueError("Cleft=None with rank-4 X requires a dummy left leg of X.")
            X = X[:, :, 0, :]
        D = A.shape[0]
        Cleft = np.eye(D)
        if X.ndim == 2:
            return np.einsum("ab,acp,pq,bdq->cd", Cleft, B, X, A)
        if X.ndim == 3:
            return np.einsum("ab,acp,pqx,bdq->cdx", Cleft, B, X, A)
        raise ValueError("Invalid rank of X.")

    Cleft = np.asarray(Cleft)
    ranks = (Cleft.ndim, X.ndim)
    if ranks == (2, 2):
        return np.einsum("ab,acp,pq,bdq->cd", Cleft, B, X, A)
    if ranks == (3, 2):
        return np.einsum("abx,acp,pq,bdq->cdx", Cleft, B, X, A)
    if ranks == (2, 3):
        return np.einsum("ab,acp,pqx,bdq->cdx", Cleft, B, X, A)
    if ranks == (3, 3):
        return np.einsum("abx,acp,pqx,bdq->cd", Cleft, B, X, A)
    if ranks == (3, 4):
        return np.einsum("abx,acp,pqxy,bdq->cdy", Cleft, B, X, A)
    raise ValueError("Invalid ranks of Cleft and X.")
