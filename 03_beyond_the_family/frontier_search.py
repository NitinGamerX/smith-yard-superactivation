"""
Step 2 -- the privacy / PPT-margin frontier.

For each margin eta, search the key/shield family (keyshield.py) for the channel with the
largest private information I(X;B) - I(X;E) (paper's ensemble) subject to
    lambda_min(J^{T_B}) >= eta      (strictly PPT with margin eta).
Each optimum is then CERTIFIED (keyshield.certify): mixed with just enough depolarizing
noise that its margin is provably >= eta, and all reported numbers are for that channel.

Writes results/frontier.json, results/best_kraus_eta*.npy (certified channels) and
results/best_vector_eta*.npy (optimiser solutions, used to warm-start the next margin).

Run:  python frontier_search.py                 (all margins, about 10 minutes)
      python frontier_search.py 1e-3 2e-3       (only these margins; reuses saved results)
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import minimize

import keyshield as ks

HERE = pathlib.Path(__file__).resolve().parent
ETAS = [0.0, 1e-4, 2e-4, 4e-4, 6e-4, 8e-4, 1e-3, 1.1e-3, 1.2e-3, 1.3e-3]
rng = np.random.default_rng(0)


def optimise(eta, v_init):
    cons = {"type": "ineq", "fun": lambda v: ks.pt_eigenvalues(ks.kraus_from_vector(v)) - eta}
    res = minimize(lambda v: -ks.private_info(ks.kraus_from_vector(v)), v_init, method="SLSQP",
                   constraints=[cons], options={"maxiter": 300, "ftol": 1e-10})
    return res.x


RES = HERE / "results"
RES.mkdir(exist_ok=True)
OUT = RES / "frontier.json"
rows = {r["eta"]: r for r in json.loads(OUT.read_text())} if OUT.exists() else {}
todo = [float(a) for a in sys.argv[1:]] or ETAS

for eta in todo:
    t0 = time.time()
    done_below = [e for e in rows if e < eta and (RES / f"best_vector_eta{e:.1e}.npy").exists()]
    v_prev = np.load(RES / f"best_vector_eta{max(done_below):.1e}.npy") if done_below else ks.paper_vector()
    starts = [v_prev, ks.paper_vector() + 0.05 * rng.normal(size=v_prev.size)]
    best = None
    for v_init in starts:
        x = optimise(eta, v_init)
        K, d = ks.certify(ks.kraus_from_vector(x), eta)
        p = ks.private_info(K)
        if best is None or p > best[0]:
            best = (p, K, d, x)
    p, K, d, x = best
    margin = ks.pt_eigenvalues(K).min()
    np.save(RES / f"best_kraus_eta{eta:.1e}.npy", np.array(K))
    np.save(RES / f"best_vector_eta{eta:.1e}.npy", x)
    rows[eta] = {"eta": eta, "private_info": p, "superactivation_rate": p / 2,
                 "certified_margin": margin, "repair_weight": d}
    OUT.write_text(json.dumps([rows[e] for e in sorted(rows)], indent=1))
    print(f"eta = {eta:.1e}: private info = {p:+.6f} (rate {p / 2:+.6f}), "
          f"certified margin = {margin:.2e}, repair weight = {d:.1e}  [{time.time() - t0:.0f} s]", flush=True)

print("results written to results/frontier.json")
