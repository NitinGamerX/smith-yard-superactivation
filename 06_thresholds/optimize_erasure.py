"""
Step 5, part A -- how far can the erasure probability go?

Maximise eps*(psi) = H(R|E) / (H(R|E) + H(R|B)) over pure inputs psi[r, a, c] (C goes into a
4-dim 50%-type erasure channel, so rank(rho^{RA}) <= 4; R has dimension r), for
  * the paper's channel, and
  * the certified Step 2 optimum (results/best_kraus_eta0.0e+00.npy in Step 2).
Multi-start L-BFGS-B: the paper's input (padded) plus random starts, for r = 4 and r = 8.
Writes results/erasure.json and results/best_input_erasure_<channel>.npy.
Run:  python optimize_erasure.py                   (both channels, about 6 minutes)
      python optimize_erasure.py step2_optimum     (one channel; results are merged)
"""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import thresholds as th  # noqa: E402
import qtools as qt  # noqa: E402

CHANNELS = {"paper": qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER),
            "step2_optimum": list(np.load(HERE.parents[0] / "03_beyond_the_family" / "results"
                                          / "best_kraus_eta0.0e+00.npy"))}
N_RANDOM = {"paper": 30, "step2_optimum": 4}
R_VALUES = {"paper": (4, 8), "step2_optimum": (4,)}     # the Step 2 channel is slow (24-dim environment)
rng = np.random.default_rng(0)
OUT = HERE / "results" / "erasure.json"
out = json.loads(OUT.read_text()) if OUT.exists() else {}
for cname in (sys.argv[1:] or list(CHANNELS)):
    K = CHANNELS[cname]
    V = th.stinespring(K)
    best = (-1, None, None)
    for r in R_VALUES[cname]:
        def unpack(v, r=r):
            return th.normalise((v[:16 * r] + 1j * v[16 * r:]).reshape(r, 4, 4))
        starts = [np.concatenate([th.paper_input(r).real.ravel(), th.paper_input(r).imag.ravel()])
                  + 1e-3 * rng.normal(size=32 * r)]
        starts += [rng.normal(size=32 * r) for _ in range(N_RANDOM[cname])]
        vals = []
        for s in starts:
            res = minimize(lambda v: -th.eps_star(V, unpack(v)), s, method="L-BFGS-B", options={"maxiter": 300})
            vals.append(-res.fun)
            if -res.fun > best[0]:
                best = (-res.fun, unpack(res.x), r)
        print(f"{cname}, r = {r}: from the paper's input {vals[0]:.6f}; best of {len(vals) - 1} random starts "
              f"{max(vals[1:]):.6f}; random starts above 0.5001: {sum(v > 0.5001 for v in vals[1:])}", flush=True)
    eps, psi, r = best
    hE, hB = th.cond_entropies(V, psi)
    paper_eps = th.eps_star(V, th.paper_input())
    out[cname] = {"eps_star_best": eps, "r": r, "H(R|E)": hE, "H(R|B)": hB, "eps_star_paper_input": paper_eps}
    np.save(HERE / "results" / f"best_input_erasure_{cname}.npy", psi)
    print(f"  -> best eps* = {eps:.6f} (paper's input: {paper_eps:.6f}); H(R|E) = {hE:.5f}, H(R|B) = {hB:.5f}")
    OUT.write_text(json.dumps(out, indent=1))
