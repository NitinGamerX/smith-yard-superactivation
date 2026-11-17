"""
Shared numerical tools for the project.

Conventions (used everywhere in this repository):
  * logarithms are base 2; entropies are von Neumann entropies in bits;
  * a channel is a list of Kraus operators K_k with sum_k K_k^dag K_k = I;
  * the two-qubit input is ordered key (A1) then shield (A2), so np.kron(a, b)
    acts as a on the key and b on the shield;
  * the complementary channel (what the environment / eavesdropper holds) is
    taken from the Kraus representation: [N^c(rho)]_{kl} = Tr(K_k rho K_l^dag).
"""
import numpy as np
from numpy.linalg import eigvalsh

# ---------------------------------------------------------------- basic matrices
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
P0 = np.diag([1, 0]).astype(complex)
P1 = np.diag([0, 1]).astype(complex)

Q_PAPER = 2 - np.sqrt(2)          # = sqrt2 / (1 + sqrt2)
THETA_PAPER = np.pi / 8


# ---------------------------------------------------------------- entropies
def entropy(rho):
    """von Neumann entropy in bits."""
    w = eigvalsh((rho + rho.conj().T) / 2)
    w = w[w > 1e-13]
    return float(-(w * np.log2(w)).sum())


def h2(p):
    """Binary entropy in bits."""
    return entropy(np.diag([p, 1 - p]))


def holevo(states, probs=None):
    """Holevo quantity chi = H(sum p_x rho_x) - sum p_x H(rho_x)."""
    n = len(states)
    probs = np.full(n, 1 / n) if probs is None else np.asarray(probs)
    avg = sum(p * s for p, s in zip(probs, states))
    return entropy(avg) - sum(p * entropy(s) for p, s in zip(probs, states))


# ---------------------------------------------------------------- channels
def apply(kraus, rho):
    """Channel output N(rho) = sum_k K_k rho K_k^dag."""
    return sum(K @ rho @ K.conj().T for K in kraus)


def complement(kraus, rho):
    """Complementary channel output [N^c(rho)]_{kl} = Tr(K_k rho K_l^dag)."""
    n = len(kraus)
    return np.array([[np.trace(kraus[k] @ rho @ kraus[l].conj().T) for l in range(n)]
                     for k in range(n)])


def choi(kraus):
    """Normalised Choi state (id_R (x) N)(Phi), ordered R then output."""
    d = kraus[0].shape[1]
    J = 0
    for i in range(d):
        for j in range(d):
            Eij = np.zeros((d, d), dtype=complex)
            Eij[i, j] = 1
            J = J + np.kron(Eij, apply(kraus, Eij)) / d
    return J


def partial_transpose_output(J, d_in, d_out):
    """Partial transpose of a Choi matrix on its output factor."""
    return J.reshape(d_in, d_out, d_in, d_out).transpose(0, 3, 2, 1).reshape(d_in * d_out, d_in * d_out)


def min_pt_eigenvalue(kraus):
    """Smallest eigenvalue of the partially transposed Choi matrix (>= 0 iff PPT)."""
    d_in, d_out = kraus[0].shape[1], kraus[0].shape[0]
    return eigvalsh(partial_transpose_output(choi(kraus), d_in, d_out)).min()


# ---------------------------------------------------------------- the paper's family
def family_kraus(q, theta, printed_sign=False):
    """
    Kraus operators of the family N_{q,theta}:
        sqrt(q/2) I(x)|0><0|,  sqrt(q/2) Z(x)|1><1|,  sqrt(q/4) Z(x)Y,  sqrt(q/4) I(x)X,
        sqrt(1-q) X(x)M0,      sqrt(1-q) Y(x)M1,
    with M0 = diag(cos t, sin t) and M1 = diag(sin t, -cos t).
    (q, theta) = (2 - sqrt2, pi/8) is the paper's channel.
    printed_sign=True drops the minus sign in M1, as printed in the paper.
    """
    c, s = np.cos(theta), np.sin(theta)
    M0 = np.diag([c, s]).astype(complex)
    M1 = np.diag([s, c] if printed_sign else [s, -c]).astype(complex)
    return [np.sqrt(q / 2) * np.kron(I2, P0),
            np.sqrt(q / 2) * np.kron(Z, P1),
            np.sqrt(q / 4) * np.kron(Z, Y),
            np.sqrt(q / 4) * np.kron(I2, X),
            np.sqrt(1 - q) * np.kron(X, M0),
            np.sqrt(1 - q) * np.kron(Y, M1)]


def paper_ensemble():
    """The paper's ensemble rho_x = |x><x| (x) I/2, x in {0, 1}, equiprobable."""
    return [np.kron(np.diag([1.0 - x, x]).astype(complex), I2 / 2) for x in (0, 1)]


def private_information(kraus, states, probs=None):
    """Returns (I(X;B), I(X;E)) for an ensemble sent through the channel."""
    B = [apply(kraus, r) for r in states]
    E = [complement(kraus, r) for r in states]
    return holevo(B, probs), holevo(E, probs)
