"""
Step 3 -- the small-noise expansion of Holevo quantities (Lemma 1 and Theorem 3 in notes.md).

For a channel N, a noise channel M and the mixture N_d = (1-d) N + d M:

  * Bob's state for input rho is N_d(rho) = (1-d) N(rho) + d M(rho);
  * the environment's entropy equals the entropy of the joint state of Bob's output and a
    reference R purifying rho:  H(E) = H(BR),  with
        Omega_d(rho) = (1-d) (N (x) id)(psi_rho) + d (M (x) id)(psi_rho).

Lemma 1: H((1-d) w + d s) = H(w) + d log2(1/d) Tr(P_ker(w) s) + O(d).
So every Holevo quantity picks up a  d log2(1/d)  term whose coefficient is a difference of
"kernel weights"  k(w, s) = Tr(P_ker(w) s):

  kappa_E = k(Omega_N(avg), Omega_M(avg)) - sum_x p_x k(Omega_N(rho_x), Omega_M(rho_x))
  kappa_B = k(N(avg), M(avg))             - sum_x p_x k(N(rho_x), M(rho_x))

and the private information behaves as  P(d) = P(0) + (kappa_B - kappa_E) d log2(1/d) + O(d).
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt  # noqa: E402

RANK_TOL = 1e-10


def purification(rho):
    """Purification of rho on A (x) R, with R of dimension rank(rho); returned as a vector."""
    w, V = np.linalg.eigh(rho)
    keep = w > RANK_TOL
    w, V = w[keep], V[:, keep]
    r = len(w)
    return sum(np.sqrt(w[i]) * np.kron(V[:, i], np.eye(r)[i]) for i in range(r)), r


def joint_output_reference(kraus, rho):
    """(N (x) id_R)(psi_rho): the joint state of Bob's output and the purifying reference."""
    psi, r = purification(rho)
    P = np.outer(psi, psi.conj())
    return sum(np.kron(K, np.eye(r)) @ P @ np.kron(K, np.eye(r)).conj().T for K in kraus)


def kernel_weight(omega, sigma):
    """k(omega, sigma) = Tr(P_ker(omega) sigma): the weight sigma puts outside omega's support."""
    w, V = np.linalg.eigh(omega)
    Pk = V[:, w < RANK_TOL]
    return float(np.real(np.trace(Pk.conj().T @ sigma @ Pk)))


def rank(omega):
    return int((np.linalg.eigvalsh(omega) > RANK_TOL).sum())


def kappas(kraus, noise, states, probs=None):
    """Return (kappa_E, kappa_B, details) for the mixture (1-d) kraus + d noise."""
    n = len(states)
    probs = np.full(n, 1 / n) if probs is None else np.asarray(probs)
    avg = sum(p * s for p, s in zip(probs, states))

    def env_k(rho):
        return kernel_weight(joint_output_reference(kraus, rho), joint_output_reference(noise, rho))

    def bob_k(rho):
        return kernel_weight(qt.apply(kraus, rho), qt.apply(noise, rho))

    kE = env_k(avg) - sum(p * env_k(r) for p, r in zip(probs, states))
    kB = bob_k(avg) - sum(p * bob_k(r) for p, r in zip(probs, states))
    details = {
        "env_rank_avg": [rank(joint_output_reference(kraus, avg)), joint_output_reference(kraus, avg).shape[0]],
        "env_rank_x": [[rank(joint_output_reference(kraus, r)), joint_output_reference(kraus, r).shape[0]] for r in states],
        "bob_rank_avg": [rank(qt.apply(kraus, avg)), avg.shape[0]],
        "bob_rank_x": [[rank(qt.apply(kraus, r)), r.shape[0]] for r in states],
        "env_kernel_weight_avg": env_k(avg), "env_kernel_weight_x": [env_k(r) for r in states],
    }
    return kE, kB, details


def mixture(kraus, noise, d):
    """Kraus operators of (1-d) N + d M (the environment also holds which branch occurred)."""
    return [np.sqrt(1 - d) * K for K in kraus] + [np.sqrt(d) * K for K in noise]
