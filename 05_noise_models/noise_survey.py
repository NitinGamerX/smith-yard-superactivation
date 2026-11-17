"""
Step 4, part A -- which noise models make superactivation fragile?

For the paper's channel and the Step 2 optimum, and for 18 physical noise models
(depolarizing / dephasing / amplitude damping, before or after the channel, on the key,
the shield or both) plus Step 3's global depolarizing mixture, this computes
  * the generalised coefficients kappa_E, kappa_B (noise_models.coefficients);
  * the measured slope of [P(g) - P(0)] / g against log2(1/g) at g = 1e-9, 1e-10, as a check;
  * the noise strength g* at which the private information reaches zero (if it does);
  * the private information left at g = 1e-3.
Writes results/survey.json, results/survey_table.md and figures/survey.png.
Run:  python noise_survey.py      (about 1 minute)
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "03_beyond_the_family"))
import noise_models as nm  # noqa: E402
import keyshield as ks  # noqa: E402
import qtools as qt  # noqa: E402
from noise_survey_models import all_models  # noqa: E402

ENS = qt.paper_ensemble()
CHANNELS = {"paper": qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER),
            "step2_optimum": ks.kraus_from_vector(np.load(HERE.parents[0] / "03_beyond_the_family" / "results"
                                                          / "best_vector_eta0.0e+00.npy"))}


def models(K):
    return all_models(K, ks.DEPOL)


def measured_slope(fam):
    f0 = nm.private_info(fam, 0.0)
    g1, g2 = 1e-9, 1e-10
    y1, y2 = (nm.private_info(fam, g1) - f0) / g1, (nm.private_info(fam, g2) - f0) / g2
    return (y2 - y1) / (np.log2(1 / g2) - np.log2(1 / g1))


def zero_crossing(fam):
    grid = np.concatenate([np.logspace(-6, -1, 60), np.linspace(0.11, 1, 30)])
    vals = [nm.private_info(fam, g) for g in grid]
    for (a, fa), (b, fb) in zip(zip(grid, vals), zip(grid[1:], vals[1:])):
        if fa > 0 >= fb:
            return brentq(lambda g: nm.private_info(fam, g), a, b, xtol=1e-10)
    return None


results = {}
for cname, K in CHANNELS.items():
    P0 = nm.private_info(lambda g: K, 0.0)
    rows = []
    for mname, fam in models(K).items():
        kE, kB, _, _ = nm.coefficients(fam, ENS)
        rows.append({"model": mname, "kappa_E": kE, "kappa_B": kB, "predicted_slope": kB - kE,
                     "measured_slope": measured_slope(fam), "g_star": zero_crossing(fam),
                     "P_at_1e-3": nm.private_info(fam, 1e-3), "P0": P0})
    results[cname] = rows
    print(f"=== {cname}  (P(0) = {P0:.6f})")
    print(f"{'model':42s} {'kappa_E':>8s} {'kappa_B':>8s} {'pred.':>8s} {'meas.':>8s} {'g*':>9s} {'P(1e-3)':>9s}")
    for r in rows:
        gs = f"{r['g_star']:.5f}" if r["g_star"] else "none"
        print(f"{r['model']:42s} {r['kappa_E']:8.4f} {r['kappa_B']:8.4f} {r['predicted_slope']:+8.4f} "
              f"{r['measured_slope']:+8.4f} {gs:>9s} {r['P_at_1e-3']:+9.5f}")

(HERE / "results" / "survey.json").write_text(json.dumps(results, indent=1))
with open(HERE / "results" / "survey_table.md", "w") as f:
    for cname, rows in results.items():
        f.write(f"### {cname} (P(0) = {rows[0]['P0']:.6f})\n\n| noise model | κ_E | κ_B | κ_B − κ_E | measured | g* | P at g = 10⁻³ |\n|---|---|---|---|---|---|---|\n")
        for r in rows:
            gs = f"{r['g_star']:.5f}" if r["g_star"] else "none"
            f.write(f"| {r['model']} | {r['kappa_E']:.4f} | {r['kappa_B']:.4f} | {r['predicted_slope']:+.4f} | "
                    f"{r['measured_slope']:+.4f} | {gs} | {r['P_at_1e-3']:+.5f} |\n")
        f.write("\n")

# ---------------------------------------------------------------- figure (paper's channel)
NAVY, BLUE, ORANGE, GREY = "#12233D", "#1B5FA8", "#B5470B", "#8A93A3"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})
rows = results["paper"]
names = [r["model"] for r in rows]
y = np.arange(len(rows))[::-1]
colors = [GREY if "Step 3" in n else (BLUE if n.startswith("input") else ORANGE) for n in names]
fig, axes = plt.subplots(1, 2, figsize=(16, 7.5), sharey=True)
ax = axes[0]
ax.barh(y, [r["kappa_E"] - r["kappa_B"] for r in rows], color=colors)
ax.set_yticks(y, names)
ax.set_xlabel(r"$\kappa_E-\kappa_B$  (coefficient of the $-g\log_2(1/g)$ loss)")
ax.set_title("(a) Strength of the singular loss, paper's channel")
ax.axvline(0, color=NAVY, lw=1)
ax = axes[1]
gst = [r["g_star"] if r["g_star"] else np.nan for r in rows]
ax.barh(y, gst, color=colors)
for yi, g in zip(y, gst):
    ax.text((g if np.isfinite(g) else 1e-4) * 1.15, yi, f"{g:.4f}" if np.isfinite(g) else "never", va="center", fontsize=9)
ax.set_xscale("log")
ax.set_xlim(1e-4, 3)
ax.set_xlabel(r"noise strength $g^*$ at which the private information reaches zero")
ax.set_title("(b) How much noise superactivation survives")
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BLUE, ORANGE, GREY)]
ax.legend(handles, ["noise before the channel", "noise after the channel", "Step 3 reference"], loc="lower right")
fig.tight_layout()
fig.savefig(HERE / "figures" / "survey.png", dpi=170, facecolor="white")
print("wrote results/survey.json, results/survey_table.md, figures/survey.png")
