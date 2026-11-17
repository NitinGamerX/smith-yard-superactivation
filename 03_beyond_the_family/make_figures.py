"""
Step 2 -- figure: the privacy / PPT-margin frontier, and what the optimum gives up.

Reads results/frontier.json and the saved channels; computes the reference line
"paper's channel + depolarizing noise" directly. Writes figures/frontier.png.
Run:  python make_figures.py      (about 10 seconds)
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt  # noqa: E402
import keyshield as ks  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
NAVY, BLUE, ORANGE, GREY = "#12233D", "#1B5FA8", "#B5470B", "#8A93A3"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})

rows = json.loads((HERE / "results" / "frontier.json").read_text())
eta = np.array([r["eta"] for r in rows])
priv = np.array([r["private_info"] for r in rows])

# reference: paper's channel mixed with depolarizing noise (margin = delta/16 exactly)
K0 = qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER)
deltas = np.linspace(0, 0.0056, 29)
dep_margin, dep_priv = [], []
for d in deltas:
    K = [np.sqrt(1 - d) * k for k in K0] + [np.sqrt(d) * k for k in ks.DEPOL]
    dep_margin.append(ks.pt_eigenvalues(K).min())
    dep_priv.append(ks.private_info(K))
dep_margin, dep_priv = np.array(dep_margin), np.array(dep_priv)
zero_dep = dep_margin[np.argmax(dep_priv < 0)]
zero_opt = np.interp(0, priv[::-1], eta[::-1])
print(f"privacy runs out at margin {zero_dep:.2e} (paper + noise) vs {zero_opt:.2e} (optimised family): "
      f"ratio {zero_opt / zero_dep:.1f}")

fig, axes = plt.subplots(1, 2, figsize=(15, 5.4), gridspec_kw={"width_ratios": [1.35, 1]})
ax = axes[0]
ax.axhline(0, color=GREY, lw=1)
ax.plot(dep_margin * 1e3, dep_priv, color=ORANGE, lw=2.5, label="paper's channel + depolarizing noise")
ax.plot(eta * 1e3, priv, "o-", color=BLUE, lw=2.5, ms=7, label="optimised key/shield family (certified)")
ax.plot([0], [1 - qt.h2(qt.Q_PAPER)], "s", color=ORANGE, ms=10, zorder=5)
ax.annotate("paper: 0.0213", (0, 1 - qt.h2(qt.Q_PAPER)), xytext=(0.12, 0.0165), fontsize=11,
            arrowprops=dict(arrowstyle="-", color=ORANGE))
ax.annotate(f"optimum: {priv[0]:.4f}", (0, priv[0]), xytext=(0.12, 0.0262), fontsize=11,
            arrowprops=dict(arrowstyle="-", color=BLUE))
ax.set_xlabel(r"PPT margin $\eta=\lambda_{\min}(J^{T_B})$  ($\times 10^{-3}$)")
ax.set_ylabel("private information  I(X;B) − I(X;E)  (bits)")
ax.set_title("(a) How much privacy survives a given PPT margin")
ax.set_ylim(-0.004, 0.029)
ax.legend(loc="upper right", fontsize=11, framealpha=0.95)

ax = axes[1]
names = ["paper", r"optimum, $\eta=0$", r"optimum, $\eta=10^{-3}$"]
chans = [K0, list(np.load(HERE / "results" / "best_kraus_eta0.0e+00.npy")),
         list(np.load(HERE / "results" / "best_kraus_eta1.0e-03.npy"))]
vals = np.array([qt.private_information(K, qt.paper_ensemble()) for K in chans])
x = np.arange(3)
ax.bar(x - 0.2, vals[:, 0], 0.38, color=BLUE, label="I(X;B), Bob")
ax.bar(x + 0.2, vals[:, 1], 0.38, color=ORANGE, label="I(X;E), environment")
for i, (b, e) in enumerate(vals):
    ax.text(i, max(b, e) + 0.0012, f"private: {b - e:.4f}", ha="center", fontsize=11)
ax.set_xticks(x, names)
ax.set_ylabel("bits")
ax.set_ylim(0, 0.036)
ax.set_title("(b) The optimum lets the environment learn a little")
ax.legend(loc="upper right", fontsize=11, framealpha=0.95)

fig.tight_layout()
out = HERE / "figures" / "frontier.png"
fig.savefig(out, dpi=180, facecolor="white")
print(f"figure written to {out.relative_to(HERE)}")
