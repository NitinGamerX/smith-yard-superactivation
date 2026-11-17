"""
Shared definitions for Step 2: the key/shield channel family and its certification.

A channel in the family has Kraus operators  a (x) b_{a,j}  where a runs over the key
Paulis I, Z (no flip) and X, Y (flip), and b_{a,j}, j = 1..R, are arbitrary 2x2 shield
operators with  sum_{a,j} b_{a,j}^dag b_{a,j} = I.  Its Choi state therefore has a
Bell-diagonal key:  J = sum_beta p_beta  beta_key (x) sigma_beta_shield  (notes, Eq. 1).
The paper's channel is the member with R = 2 given by paper_vector().
"""
import pathlib
import sys

import numpy as np
from numpy.linalg import eigvalsh
from scipy.linalg import sqrtm

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt  # noqa: E402

PAULIS = [qt.I2, qt.Z, qt.X, qt.Y]          # key Paulis: I, Z keep the key bit; X, Y flip it
R = 2                                        # shield operators per key Pauli
DEPOL = [np.kron(a, b) / 4 for a in (qt.I2, qt.X, qt.Y, qt.Z) for b in (qt.I2, qt.X, qt.Y, qt.Z)]


def kraus_from_vector(v, r=R):
    """Map an unconstrained real vector to a valid channel in the family (via polar decomposition)."""
    n = 8 * r * 2
    G = (v[:n] + 1j * v[n:]).reshape(8 * r, 2)
    W = G @ np.linalg.inv(sqrtm(G.conj().T @ G))     # W^dag W = I  <=>  sum_j b_j^dag b_j = I
    shields = W.reshape(4 * r, 2, 2)
    return [np.kron(PAULIS[i // r], shields[i]) for i in range(4 * r)]


def paper_vector():
    """Parameter vector of the paper's channel (q = 2 - sqrt2, theta = pi/8)."""
    q, c, s = qt.Q_PAPER, np.cos(np.pi / 8), np.sin(np.pi / 8)
    shields = [np.sqrt(q / 2) * qt.P0, np.sqrt(q / 4) * qt.X,          # key I
               np.sqrt(q / 2) * qt.P1, np.sqrt(q / 4) * qt.Y,          # key Z
               np.sqrt(1 - q) * np.diag([c, s]), np.zeros((2, 2)),     # key X
               np.sqrt(1 - q) * np.diag([s, -c]), np.zeros((2, 2))]    # key Y
    G = np.concatenate(shields, axis=0).astype(complex)
    return np.concatenate([G.real.ravel(), G.imag.ravel()])


def pt_eigenvalues(kraus):
    return eigvalsh(qt.partial_transpose_output(qt.choi(kraus), 4, 4))


def private_info(kraus):
    ixb, ixe = qt.private_information(kraus, qt.paper_ensemble())
    return ixb - ixe


def certify(kraus, eta):
    """
    Make the PPT margin provably >= eta by mixing in the completely depolarizing channel D,
    whose Choi state is I/16:  lambda_min((1-d) J^T + d I/16) >= (1-d) lambda_min + d/16.
    Returns (certified Kraus list, mixing weight d).
    """
    lam = pt_eigenvalues(kraus).min()
    if lam >= eta:
        return kraus, 0.0
    d = (eta - lam) / (1 / 16 - lam)
    return [np.sqrt(1 - d) * k for k in kraus] + [np.sqrt(d) * k for k in DEPOL], d
