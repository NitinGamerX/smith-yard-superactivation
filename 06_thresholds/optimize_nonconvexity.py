"""
Step 5, part B -- how far can the non-convexity range go?

Maximise p*(psi) = 2 Ibar / (2 Ibar - J) over pure inputs psi[r, a, c] for two uses of the
flagged mixture M_p of the paper's channel and the 4-dim 50% erasure channel
(A goes into the first use, C into the second; R, of dimension r, is kept).
Multi-start L-BFGS-B from the paper's input and random starts.
Writes results/nonconvexity.json and results/best_input_nonconvexity.npy.

Run:  python optimize_nonconvexity.py [number_of_random_starts]   (a few seconds per start)
      python optimize_nonconvexity.py 0 --fixed-p                  (fixed-p test, about 3 minutes)
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import thresholds as th  # noqa: E402
import qtools as qt  # noqa: E402

V = th.stinespring(qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER))
R = 4
n_random = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 3
rng = np.random.default_rng(5)
OUT = HERE / "results" / "nonconvexity.json"
log = json.loads(OUT.read_text()) if OUT.exists() else {"runs": []}


def unpack(v):
    return th.normalise((v[:16 * R] + 1j * v[16 * R:]).reshape(R, 4, 4))


def objective(v):
    J, Ibar = th.nonconvexity_terms(V, unpack(v))
    return -(2 * Ibar / (2 * Ibar - J)) if Ibar > 0 else -Ibar     # push Ibar positive first


paper = th.paper_input(R)
starts = [("paper input", np.concatenate([paper.real.ravel(), paper.imag.ravel()]) + 1e-3 * rng.normal(size=32 * R))]
starts += [(f"random {k}", rng.normal(size=32 * R)) for k in range(n_random)]
for label, s in starts:
    t0 = time.time()
    res = minimize(objective, s, method="L-BFGS-B", options={"maxiter": 400})
    psi = unpack(res.x)
    J, Ibar = th.nonconvexity_terms(V, psi)
    ps = th.p_star(V, psi)
    log["runs"].append({"start": label, "p_star": ps, "J": J, "Ibar": Ibar})
    best = max(log["runs"], key=lambda r: r["p_star"])
    if ps >= best["p_star"]:
        np.save(HERE / "results" / "best_input_nonconvexity.npy", psi)
    print(f"{label:12s}: p* = {ps:.6f}  (J = {J:+.6f}, Ibar = {Ibar:+.6f})  [{time.time() - t0:.0f} s]", flush=True)
    OUT.write_text(json.dumps(log, indent=1))
best = max(log["runs"], key=lambda r: r["p_star"])
print(f"best so far: p* = {best['p_star']:.6f} (paper's input: 0.044045)")

# ---------------------------------------------------------------- fixed-p test
# Directly ask: at a mixing probability p ABOVE the threshold, does any input give positive
# coherent information  F = p^2 J + 2 p (1-p) Ibar  for two uses?   (python ... --fixed-p)
if "--fixed-p" in sys.argv:
    fixed = {}
    for p in (0.040, 0.044, 0.046, 0.05, 0.06):
        def F(v, p=p):
            J, Ibar = th.nonconvexity_terms(V, unpack(v))
            return -(p * p * J + 2 * p * (1 - p) * Ibar)
        vals = []
        inits = [np.concatenate([paper.real.ravel(), paper.imag.ravel()]) + 1e-3 * rng.normal(size=32 * R)]
        inits += [rng.normal(size=32 * R) for _ in range(12)]
        for s in inits:
            vals.append(-minimize(F, s, method="L-BFGS-B", options={"maxiter": 400}).fun)
        fixed[p] = {"from_paper_input": vals[0], "best_random": max(vals[1:]), "best": max(vals)}
        print(f"p = {p:.3f}: max I_c(M_p (x) M_p) from the paper's input {vals[0]:+.3e}; "
              f"best of 12 random starts {max(vals[1:]):+.3e}", flush=True)
    log["fixed_p"] = fixed
    OUT.write_text(json.dumps(log, indent=1))
