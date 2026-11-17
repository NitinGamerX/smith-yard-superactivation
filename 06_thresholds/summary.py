"""
Step 5 -- summary table and figure.

For the paper's channel and the certified Step 2 optimum, with the paper's input and with the
best inputs found (optimize_*.py), computes both thresholds and plots
  (a) I_c(N (x) A_eps) against the erasure probability eps;
  (b) the two-use coherent information of the flagged mixture M_p against p.
Writes results/summary.json and figures/thresholds.png.
Run:  python summary.py      (about 30 seconds)
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import thresholds as th  # noqa: E402
import qtools as qt  # noqa: E402

CH = {"paper": qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER),
      "step2_optimum": list(np.load(HERE.parents[0] / "03_beyond_the_family" / "results" / "best_kraus_eta0.0e+00.npy"))}
psi0 = th.paper_input()
out, curves = {}, {}
for name, K in CH.items():
    V = th.stinespring(K)
    best_eps_psi = np.load(HERE / "results" / f"best_input_erasure_{name}.npy")
    J, Ibar = th.nonconvexity_terms(V, psi0)
    out[name] = {"eps_star_paper_input": th.eps_star(V, psi0), "eps_star_best_input": th.eps_star(V, best_eps_psi),
                 "J_paper_input": J, "Ibar_paper_input": Ibar, "p_star_paper_input": th.p_star(V, psi0)}
    eps = np.linspace(0.495, 0.512, 69)
    ps = np.linspace(0, 0.07, 71)
    curves[name] = {"eps": eps, "ic_eps": [th.ic_with_erasure(V, psi0, e) for e in eps],
                    "p": ps, "ic_p": [(p * p * J + 2 * p * (1 - p) * Ibar) / 2 for p in ps]}
    print(f"{name}: eps* = {out[name]['eps_star_paper_input']:.6f} (paper's input), "
          f"{out[name]['eps_star_best_input']:.6f} (best input found); "
          f"J = {J:+.6f}, Ibar = {Ibar:+.6f}, p* = {out[name]['p_star_paper_input']:.6f}")
nc = json.loads((HERE / "results" / "nonconvexity.json").read_text())
out["paper_nonconvexity_search"] = {"best_p_star": max(r["p_star"] for r in nc["runs"]), "fixed_p": nc.get("fixed_p")}
(HERE / "results" / "summary.json").write_text(json.dumps(out, indent=1))

NAVY, BLUE, ORANGE, GREY = "#12233D", "#1B5FA8", "#B5470B", "#8A93A3"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})
style = {"paper": (ORANGE, "paper's channel"), "step2_optimum": (BLUE, "Step 2 optimum")}
fig, axes = plt.subplots(1, 2, figsize=(15, 5.2))
ax = axes[0]
ax.axhline(0, color=GREY, lw=1)
ax.axvspan(0.5, 0.512, color=GREY, alpha=0.12)
ax.text(0.5075, 0.009, "erasure channel alone\nhas zero capacity", fontsize=10, color=NAVY)
for name, c in curves.items():
    col, lab = style[name]
    ax.plot(c["eps"], c["ic_eps"], color=col, lw=2.5, label=f"{lab}: ε* = {out[name]['eps_star_paper_input']:.4f}")
ax.set_xlabel(r"erasure probability $\varepsilon$")
ax.set_ylabel(r"$I_c(\mathcal{N}\otimes\mathcal{A}_\varepsilon)$ (qubits)")
ax.set_ylim(-0.012, 0.022)
ax.set_title("(a) Erasure window: superactivation for ε < ε*")
ax.legend(framealpha=0.95, loc="lower left")
ax = axes[1]
ax.axhline(0, color=GREY, lw=1)
for name, c in curves.items():
    col, lab = style[name]
    ax.plot(c["p"], np.array(c["ic_p"]) * 1e4, color=col, lw=2.5, label=f"{lab}: p* = {out[name]['p_star_paper_input']:.4f}")
ax.set_xlabel(r"probability $p$ of applying the PPT channel")
ax.set_ylabel(r"$\frac{1}{2}I_c(\mathcal{M}_p\otimes\mathcal{M}_p)$  ($\times10^{-4}$)")
ax.set_title("(b) Non-convexity window: positive for p < p*")
ax.legend(framealpha=0.95, loc="lower left")
fig.tight_layout()
fig.savefig(HERE / "figures" / "thresholds.png", dpi=170, facecolor="white")
print("wrote results/summary.json, figures/thresholds.png")
