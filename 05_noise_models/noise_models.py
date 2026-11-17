"""
Step 4 -- noise models and the generalised small-noise coefficients.

A noise model is a family of channels E_g on the 4-dim key (x) shield system with E_0 = id,
applied BEFORE the channel (N o E_g: input noise) or AFTER it (E_g o N: output noise).
Kraus operators of the composition are all products, so the environment holds the records
of both the noise and the channel.

Generalised Lemma 1 (notes.md): if Omega_g = Omega + g*Delta + O(g^2) then
    H(Omega_g) = H(Omega) + g log2(1/g) Tr(P_ker(Omega) Delta) + O(g),
and the kernel weight Tr(P_ker Delta) = lim_{g->0} Tr(P_ker Omega_g) / g.
"""
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "common"))
sys.path.insert(0, str(HERE.parents[0] / "04_noise_fragility"))
import qtools as qt  # noqa: E402
import expansion as ex  # noqa: E402

G_PROBE = 1e-9          # g used to read off lim Tr(P_ker Omega_g) / g


# ---------------------------------------------------------------- single-qubit noise
def depolarizing(p):
    return [np.sqrt(1 - 3 * p / 4) * qt.I2, np.sqrt(p / 4) * qt.X, np.sqrt(p / 4) * qt.Y, np.sqrt(p / 4) * qt.Z]


def dephasing(p):
    return [np.sqrt(1 - p) * qt.I2, np.sqrt(p) * qt.Z]


def amplitude_damping(g):
    return [np.array([[1, 0], [0, np.sqrt(1 - g)]], dtype=complex),
            np.array([[0, np.sqrt(g)], [0, 0]], dtype=complex)]


QUBIT_NOISE = {"depolarizing": depolarizing, "dephasing": dephasing, "amplitude damping": amplitude_damping}


def on_location(single, where):
    """Lift a single-qubit noise family to key (x) shield: on the key, the shield, or both."""
    def family(g):
        if where == "key":
            return [np.kron(a, qt.I2) for a in single(g)]
        if where == "shield":
            return [np.kron(qt.I2, b) for b in single(g)]
        return [np.kron(a, b) for a in single(g) for b in single(g)]
    return family


def compose(kraus, noise_family, side):
    """Return g -> Kraus list of N o E_g (side='input') or E_g o N (side='output')."""
    def family(g):
        E = noise_family(g)
        return [K @ L for K in kraus for L in E] if side == "input" else [L @ K for L in E for K in kraus]
    return family


def global_mixture(kraus, noise_kraus):
    """Step 3's model: g -> (1-g) N + g M."""
    return lambda g: ex.mixture(kraus, noise_kraus, g)


# ---------------------------------------------------------------- coefficients
def _kernel_projector(omega):
    w, V = np.linalg.eigh(omega)
    return V[:, w < ex.RANK_TOL]


def coefficients(family, states, probs=None):
    """Generalised kappa_E, kappa_B for a channel family g -> Kraus(g) with family(0) the clean channel."""
    n = len(states)
    probs = np.full(n, 1 / n) if probs is None else np.asarray(probs)
    avg = sum(p * s for p, s in zip(probs, states))
    K0, Kg = family(0.0), family(G_PROBE)

    def env_w(rho):
        P = _kernel_projector(ex.joint_output_reference(K0, rho))
        return float(np.real(np.trace(P.conj().T @ ex.joint_output_reference(Kg, rho) @ P))) / G_PROBE

    def bob_w(rho):
        P = _kernel_projector(qt.apply(K0, rho))
        return float(np.real(np.trace(P.conj().T @ qt.apply(Kg, rho) @ P))) / G_PROBE

    kE = env_w(avg) - sum(p * env_w(r) for p, r in zip(probs, states))
    kB = bob_w(avg) - sum(p * bob_w(r) for p, r in zip(probs, states))
    return kE, kB, env_w(avg), [env_w(r) for r in states]


def private_info(family, g, states=None):
    states = qt.paper_ensemble() if states is None else states
    ib, ie = qt.private_information(family(g), states)
    return ib - ie
