"""
Step 4, part B -- can a private PPT channel avoid the singular loss for EVERY noise model?

If the Choi state J (the environment-side state for the average input) is full rank, its
kernel is empty, so the first term of kappa_E vanishes and kappa_E <= 0 for every noise
model: no infinite initial slope. Requiring lambda_min(J) >= mu makes this quantitative.

For each mu we maximise the private information over the key/shield family with R = 4
shield operators per key Pauli (16 Kraus operators, enough for a full-rank Choi state),
subject to   lambda_min(J^{T_B}) >= 0  (PPT)   and   lambda_min(J) >= mu.
The search starts from the baseline below (re-expressed with R = 4), so it can only improve on it;
its result is certified for PPT by the Step 2 repair (which only increases lambda_min(J)).

Compared with the baseline that reaches the same mu by mixing the Step 2 optimum with
depolarizing noise (lambda_min(J) = d/16).

Writes results/robust_<mu>.json and results/robust_kraus_<mu>.npy.
Run:  python robust_search.py 1e-3 3e-3 1e-2      (a few minutes per value)
"""
import json
import pathlib
import sys
import time

import numpy as np
from numpy.linalg import eigvalsh
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "03_beyond_the_family"))
import keyshield as ks  # noqa: E402
import qtools as qt  # noqa: E402

RR = 4
rng = np.random.default_rng(11)


def kraus(v):
    return ks.kraus_from_vector(v, r=RR)


def _unused_start_from_step2():
    """Embed the Step 2 optimum (R = 2) into R = 4, plus a small random part so all 16 operators are used."""
    v2 = np.load(HERE.parents[0] / "03_beyond_the_family" / "results" / "best_vector_eta0.0e+00.npy")
    n2 = 8 * 2 * 2
    G2 = (v2[:n2] + 1j * v2[n2:]).reshape(4, 2, 2, 2)                  # Pauli, j, 2x2
    G4 = np.zeros((4, RR, 2, 2), dtype=complex)
    G4[:, :2] = G2
    G4[:, 2:] = 0.05 * (rng.normal(size=(4, RR - 2, 2, 2)) + 1j * rng.normal(size=(4, RR - 2, 2, 2)))
    G = G4.reshape(8 * RR, 2)
    return np.concatenate([G.real.ravel(), G.imag.ravel()])


def choi_min(K):
    return eigvalsh(qt.choi(K)).min()


def vector_from_kraus(K):
    """Re-express a channel whose Kraus operators are (key Pauli) (x) (shield operator) with R = 4
    shield operators per key Pauli: the shield part of each key Pauli is a 4x4 PSD matrix, so four
    operators always suffice (eigendecomposition)."""
    G = np.zeros((4, RR, 2, 2), dtype=complex)
    for a, P in enumerate(ks.PAULIS):
        S = np.zeros((4, 4), dtype=complex)
        for k in K:                                   # shield operator b with k = P (x) b, if any
            b = np.einsum("ij,iajb->ab", P.conj(), k.reshape(2, 2, 2, 2)) / 2
            if np.allclose(np.kron(P, b), k, atol=1e-10):
                S += np.outer(b.ravel(), b.ravel().conj())
        w, V = np.linalg.eigh(S)
        for j in range(RR):
            G[a, j] = np.sqrt(max(w[-1 - j], 0)) * V[:, -1 - j].reshape(2, 2)
    G = G.reshape(8 * RR, 2)
    return np.concatenate([G.real.ravel(), G.imag.ravel()])


def solve(mu, K_start):
    cons = [{"type": "ineq", "fun": lambda v: ks.pt_eigenvalues(kraus(v))},
            {"type": "ineq", "fun": lambda v: eigvalsh(qt.choi(kraus(v))) - mu}]
    v0 = vector_from_kraus(K_start)
    res = minimize(lambda v: -ks.private_info(kraus(v)), v0, method="SLSQP",
                   constraints=cons, options={"maxiter": 250, "ftol": 1e-10})
    K, d = ks.certify(kraus(res.x), 0.0)
    if ks.private_info(K) < ks.private_info(K_start):  # never report worse than the starting point
        K, d = K_start, 0.0
    return K, d


def baseline(mu):
    """Step 2 optimum (certified) mixed with depolarizing noise so that lambda_min(J) >= mu."""
    K0 = list(np.load(HERE.parents[0] / "03_beyond_the_family" / "results" / "best_kraus_eta0.0e+00.npy"))
    lam = choi_min(K0)
    d = max(0.0, (mu - lam) / (1 / 16 - lam))
    K = [np.sqrt(1 - d) * k for k in K0] + [np.sqrt(d) * k for k in ks.DEPOL]
    return K


for mu in [float(a) for a in sys.argv[1:]] or [1e-3]:
    t0 = time.time()
    B = baseline(mu)
    K, d = solve(mu, B)
    row = {"mu": mu, "private_info": ks.private_info(K), "choi_min": choi_min(K),
           "pt_margin": ks.pt_eigenvalues(K).min(), "repair_weight": d,
           "baseline_private_info": ks.private_info(B), "baseline_choi_min": choi_min(B)}
    (HERE / "results" / f"robust_{mu:.1e}.json").write_text(json.dumps(row, indent=1))
    np.save(HERE / "results" / f"robust_kraus_{mu:.1e}.npy", np.array(K))
    print(f"mu = {mu:.1e}: optimised P = {row['private_info']:+.6f} (lambda_min(J) = {row['choi_min']:.2e}, "
          f"PPT margin = {row['pt_margin']:.1e});  baseline P = {row['baseline_private_info']:+.6f}  "
          f"[{time.time() - t0:.0f} s]", flush=True)
