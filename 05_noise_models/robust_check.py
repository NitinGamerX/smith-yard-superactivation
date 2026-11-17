"""
Step 4, part B -- what a full-rank Choi state buys, and the figure.

  [1] Table of the robust search (results/robust_*.json): designed channel vs baseline.
  [2] For the designed channel at mu = 3e-4: generalised kappa_E for all 19 noise models
      (full-rank Choi => kappa_E <= 0: no singular loss asymptotically).
  [3] Its effective slope of [P(g) - P(0)] / g against log2(1/g), decade by decade, under the
      global depolarizing mixture: the singular loss is absent only for g well below mu.
Writes results/robust_check.json and figures/robust.png.
Run:  python robust_check.py      (about 20 seconds)
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "03_beyond_the_family"))
import noise_models as nm  # noqa: E402
import keyshield as ks  # noqa: E402
import qtools as qt  # noqa: E402
from noise_survey_models import all_models  # noqa: E402

ENS = qt.paper_ensemble()

# ---------------------------------------------------------------- [1]
rows = sorted((json.loads(p.read_text()) for p in (HERE / "results").glob("robust_*.json")
               if p.name != "robust_check.json"), key=lambda r: r["mu"])
print("[1] mu        designed P    baseline P")
for r in rows:
    print(f"    {r['mu']:.1e}   {r['private_info']:+.6f}    {r['baseline_private_info']:+.6f}")

# ---------------------------------------------------------------- [2]
K = list(np.load(HERE / "results" / "robust_kraus_3.0e-04.npy"))
print(f"[2] designed channel at mu = 3e-4: lambda_min(J) = {np.linalg.eigvalsh(qt.choi(K)).min():.2e}, "
      f"P(0) = {ks.private_info(K):.6f}")
kappas = {}
for name, fam in all_models(K, ks.DEPOL).items():
    kE, kB, _, _ = nm.coefficients(fam, ENS)
    kappas[name] = kE
print(f"    asymptotic kappa_E over the 19 noise models: max {max(kappas.values()):+.2e}, "
      f"min {min(kappas.values()):+.2e}  (all <= 0: no singular loss as g -> 0)")

# ---------------------------------------------------------------- [3]
fam = nm.global_mixture(K, ks.DEPOL)
fam_paper = nm.global_mixture(qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER), ks.DEPOL)
edges = [10.0 ** -e for e in np.arange(2, 10.5, 0.5)]


def decade_slopes(f):
    f0 = nm.private_info(f, 0.0)
    out = []
    for hi, lo in zip(edges[:-1], edges[1:]):
        yh, yl = (nm.private_info(f, hi) - f0) / hi, (nm.private_info(f, lo) - f0) / lo
        out.append(-(yl - yh) / (np.log2(1 / lo) - np.log2(1 / hi)))   # effective kappa_E - kappa_B
    return out


s_rob, s_pap = decade_slopes(fam), decade_slopes(fam_paper)
mids = [np.sqrt(a * b) for a, b in zip(edges[:-1], edges[1:])]
print("[3] effective coefficient of the -g log2(1/g) loss (global depolarizing), by half-decade of g:")
for m, a, b in zip(mids, s_rob, s_pap):
    print(f"    g ~ {m:.1e}:  designed {a:+.3f}   paper {b:+.3f}")
(HERE / "results" / "robust_check.json").write_text(json.dumps(
    {"search": rows, "kappa_E_designed_mu3e-4": kappas,
     "effective_coefficient": [{"g": m, "designed": a, "paper": b} for m, a, b in zip(mids, s_rob, s_pap)]}, indent=1))

# ---------------------------------------------------------------- figure
NAVY, BLUE, ORANGE, GREY = "#12233D", "#1B5FA8", "#B5470B", "#8A93A3"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})
fig, axes = plt.subplots(1, 2, figsize=(15, 5.2))
ax = axes[0]
mu = [r["mu"] * 1e4 for r in rows]
ax.axhline(0, color=GREY, lw=1)
ax.plot(mu, [r["baseline_private_info"] for r in rows], "s-", color=ORANGE, lw=2, label="Step 2 optimum + depolarizing noise")
ax.plot(mu, [r["private_info"] for r in rows], "o-", color=BLUE, lw=2, label="designed full-rank channel (R = 4)")
ax.set_xlabel(r"smallest eigenvalue of the Choi state $\mu$  ($\times10^{-4}$)")
ax.set_ylabel("private information (bits)")
ax.set_ylim(-0.005, 0.03)
ax.set_title("(a) Full rank costs privacy; design barely helps")
ax.legend(framealpha=0.95)
ax = axes[1]
ax.axhline(0, color=GREY, lw=1)
ax.axvline(3e-4, color=BLUE, lw=1, ls="--")
ax.text(3.4e-4, 0.42, r"$\mu=3\times10^{-4}$", color=BLUE)
ax.plot(mids, s_pap, "s-", color=ORANGE, lw=2, label="paper's channel")
ax.plot(mids, s_rob, "o-", color=BLUE, lw=2, label=r"designed channel, $\mu=3\times10^{-4}$")
ax.set_xscale("log")
ax.invert_xaxis()
ax.set_xlabel(r"noise strength $g$ (global depolarizing)")
ax.set_ylabel(r"effective $\kappa_E-\kappa_B$")
ax.set_title(r"(b) The singular loss disappears only for $g\ll\mu$")
ax.legend(framealpha=0.95, loc="lower left")
fig.tight_layout()
fig.savefig(HERE / "figures" / "robust.png", dpi=170, facecolor="white")
print("wrote results/robust_check.json, figures/robust.png")
