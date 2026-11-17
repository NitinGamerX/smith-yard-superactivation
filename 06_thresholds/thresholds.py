"""
Step 5 -- coherent informations of channel pairs on a general pure input psi[r, a, c],
and the two thresholds as functions of the input.

  * a channel is given by its Stinespring isometry V[b, e, a] = (K_e)_{b a};
  * psi[r, a, c]: R is kept by Alice (the reference), A goes into the first channel and
    C into the second.

Erasure window (one use of N (x) A_eps):
    I_c = (1-eps) H(R|E) - eps H(R|B)          (R = everything Alice keeps, C traced out)
    eps*(psi) = H(R|E) / (H(R|E) + H(R|B)).
Non-convexity (two uses of M_p = p N + (1-p) A_e, flagged):
    I_c(M_p (x) M_p) = p^2 J + 2 p (1-p) Ibar,   J = I_c(N (x) N),
    Ibar = [I_c(N (x) A_e) + I_c(A_e (x) N)] / 2      (the A_e (x) A_e term is zero),
    p*(psi) = 2 Ibar / (2 Ibar - J)   when Ibar > 0 > J.
"""
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "common"))
sys.path.insert(0, str(HERE.parents[0] / "03_beyond_the_family"))
import qtools as qt  # noqa: E402


def stinespring(kraus):
    return np.stack(kraus, axis=1)


def erasure_isometry(d, eps=0.5):
    V = np.zeros((d + 1, d + 1, d), dtype=complex)
    for c in range(d):
        V[c, d, c] += np.sqrt(1 - eps)
        V[d, c, c] += np.sqrt(eps)
    return V


def H(m):
    return qt.entropy(m)


def _rbec(V, psi):
    """State on R B E C after V acts on A (pure), as a tensor out[r, b, e, c]."""
    return np.einsum("bea,rac->rbec", V, psi)


def cond_entropies(V, psi):
    """H(R|E) and H(R|B) for the state with C traced out (R = Alice's kept system)."""
    o = _rbec(V, psi)
    r, b, e, _ = o.shape
    rRB = np.einsum("rbec,sxec->rbsx", o, o.conj()).reshape(r * b, r * b)
    rRE = np.einsum("rbec,sbfc->resf", o, o.conj()).reshape(r * e, r * e)
    rB = np.einsum("rbec,rxec->bx", o, o.conj())
    rE = np.einsum("rbec,rbfc->ef", o, o.conj())
    return H(rRE) - H(rE), H(rRB) - H(rB)


def eps_star(V, psi):
    hE, hB = cond_entropies(V, psi)
    return hE / (hE + hB) if hE + hB > 0 else 0.0


def ic_with_erasure(V, psi, eps=0.5):
    """I_c(N (x) A_eps) with N on A and the erasure channel on C (branch formula)."""
    o = _rbec(V, psi)
    r, b, e, c = o.shape
    rBC = np.einsum("rbec,rxey->bcxy", o, o.conj()).reshape(b * c, b * c)
    rEC = np.einsum("rbec,rbfy->ecfy", o, o.conj()).reshape(e * c, e * c)
    rB = np.einsum("rbec,rxec->bx", o, o.conj())
    rE = np.einsum("rbec,rbfc->ef", o, o.conj())
    return (1 - eps) * (H(rBC) - H(rE)) + eps * (H(rB) - H(rEC))


def ic_pair(V1, V2, psi):
    """I_c(N1 (x) N2) = H(B1 B2) - H(E1 E2), from both isometries explicitly."""
    o = np.einsum("bea,dfc,rac->rbedf", V1, V2, psi)
    r, b, e, d, f = o.shape
    rB = np.einsum("rbedf,rxeyf->bdxy", o, o.conj()).reshape(b * d, b * d)
    rE = np.einsum("rbedf,rbgdh->efgh", o, o.conj()).reshape(e * f, e * f)
    return H(rB) - H(rE)


def nonconvexity_terms(V, psi):
    """(J, Ibar) for two uses of the flagged mixture of N and the 50% erasure channel."""
    J = ic_pair(V, V, psi)
    Ibar = 0.5 * (ic_with_erasure(V, psi) + ic_with_erasure(V, psi.transpose(0, 2, 1)))
    return J, Ibar


def p_star(V, psi):
    J, Ibar = nonconvexity_terms(V, psi)
    return 2 * Ibar / (2 * Ibar - J) if Ibar > 0 else 0.0


def paper_input(r=2):
    """The paper's purified input (|000> + |111>)_{X A1 C1} (x) phi+_{A2 C2}, X as R, padded to dim r."""
    psi = np.zeros((r, 4, 4), dtype=complex)
    for x in (0, 1):
        for s in (0, 1):
            psi[x, 2 * x + s, 2 * x + s] = 0.5
    return psi


def normalise(psi):
    return psi / np.linalg.norm(psi)
