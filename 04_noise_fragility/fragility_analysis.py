"""
Step 3 -- why superactivation is fragile under noise.

  [1] Lemma 1 on random states: the d log2(1/d) coefficient of H((1-d) w + d s) is Tr(P_ker(w) s).
  [2] Paper's channel + depolarizing noise: ranks, kernel weights, kappa_E and kappa_B
      (Theorem 3), compared with the slope measured numerically down to d = 1e-8.
  [3] The same for the Step 2 optimum (raw optimiser solution at margin 0, 8 Kraus operators).
  [4] The noise level d* at which the private information reaches zero, for both channels.
  [5] The slope decade by decade: the asymptotic value holds once d is far below the smallest
      NON-ZERO eigenvalue of the states involved; above that, near-zero eigenvalues act like a
      kernel and set an "effective" coefficient.
Writes results/fragility_results.json, results/sweep.csv and figures/fragility.png.

Run:  python fragility_analysis.py      (about 30 seconds)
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
sys.path.insert(0, str(HERE.parents[0] / "common"))
sys.path.insert(0, str(HERE.parents[0] / "03_beyond_the_family"))
import qtools as qt  # noqa: E402
import keyshield as ks  # noqa: E402
import expansion as ex  # noqa: E402

rng = np.random.default_rng(3)
ENS = qt.paper_ensemble()
DEPOL = ks.DEPOL
SMALL = [1e-9, 1e-10]          # asymptotic regime: far below every non-zero eigenvalue involved
DECADES = [(1e-2, 1e-3), (1e-3, 1e-4), (1e-4, 1e-5), (1e-5, 1e-6), (1e-6, 1e-7), (1e-7, 1e-8), (1e-8, 1e-9), (1e-9, 1e-10)]


def slope_fit(f, deltas):
    """Least-squares slope of [f(d) - f(0)] / d against log2(1/d)."""
    f0 = f(0.0)
    x = np.log2(1 / np.array(deltas))
    y = np.array([(f(d) - f0) / d for d in deltas])
    return np.polyfit(x, y, 1)


# ------------------------------------------------------------------ [1] Lemma 1
print("[1] Lemma 1 on random states: coefficient of d log2(1/d) in H((1-d) w + d s)")
for n, r in ((4, 1), (6, 3), (8, 5), (16, 6), (16, 12)):
    G = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
    w = G @ G.conj().T
    w /= np.trace(w)
    F = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    s = F @ F.conj().T
    s /= np.trace(s)
    slope, _ = slope_fit(lambda d: qt.entropy((1 - d) * w + d * s), SMALL)
    print(f"    dim {n:2d}, rank {r:2d}:  measured {slope:.6f}   predicted Tr(P_ker s) = {ex.kernel_weight(w, s):.6f}")

# ------------------------------------------------------------------ [2]-[3] the two channels
channels = {
    "paper": qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER),
    "step2_optimum": ks.kraus_from_vector(np.load(HERE.parents[0] / "03_beyond_the_family" / "results"
                                                  / "best_vector_eta0.0e+00.npy")),
}
results, curves = {}, {}
for idx, (name, K) in enumerate(channels.items(), start=2):
    kE, kB, det = ex.kappas(K, DEPOL, ENS)

    def ixe(d, K=K):
        return qt.private_information(ex.mixture(K, DEPOL, d), ENS)[1]

    def priv(d, K=K):
        ib, ie = qt.private_information(ex.mixture(K, DEPOL, d), ENS)
        return ib - ie

    sE, bE = slope_fit(ixe, SMALL)
    sP, bP = slope_fit(priv, SMALL)
    d_star = brentq(priv, 1e-5, 0.05, xtol=1e-12)
    print(f"[{idx}] {name}")
    print(f"    environment-side joint state: rank {det['env_rank_avg'][0]}/{det['env_rank_avg'][1]} (average input), "
          f"{[f'{a}/{b}' for a, b in det['env_rank_x']]} (each x)")
    print(f"    Bob's states: rank {det['bob_rank_avg'][0]}/{det['bob_rank_avg'][1]} (average), "
          f"{[f'{a}/{b}' for a, b in det['bob_rank_x']]} (each x)")
    print(f"    kernel weights: average {det['env_kernel_weight_avg']:.6f}, each x {np.round(det['env_kernel_weight_x'], 6).tolist()}")
    print(f"    kappa_E = {kE:.6f}  (measured slope of I(X;E): {sE:.6f})")
    print(f"    kappa_B = {kB:.6f}")
    print(f"    P(d) = P(0) + (kappa_B - kappa_E) d log2(1/d) + b d:  predicted {kB - kE:+.6f}, "
          f"measured {sP:+.6f}, b = {bP:+.4f}")
    print(f"    private information P(0) = {priv(0.0):.6f}; reaches zero at d* = {d_star:.6f}")
    env_x = [np.linalg.eigvalsh(ex.joint_output_reference(K, r)) for r in ENS]
    small_nonzero = min(w[w > ex.RANK_TOL].min() for w in env_x)
    print(f"    smallest non-zero eigenvalue of the environment-side states for each x: {small_nonzero:.2e}")
    f0 = ixe(0.0)
    decade = []
    for hi, lo in DECADES:
        yl, yh = (ixe(lo) - f0) / lo, (ixe(hi) - f0) / hi
        decade.append((hi, lo, (yl - yh) / (np.log2(1 / lo) - np.log2(1 / hi))))
    print("    effective slope of I(X;E), decade by decade: "
          + ", ".join(f"[{hi:.0e},{lo:.0e}]: {sl:.3f}" for hi, lo, sl in decade))
    CUT = 1e-5   # treat eigenvalues below this as kernel directions ("effective" ranks)

    def k_eff(rho, K=K):
        w, V = np.linalg.eigh(ex.joint_output_reference(K, rho))
        P = V[:, w < CUT]
        return float(np.real(np.trace(P.conj().T @ ex.joint_output_reference(DEPOL, rho) @ P)))

    avg = sum(ENS) / len(ENS)
    kE_eff = k_eff(avg) - np.mean([k_eff(r) for r in ENS])
    eff_ranks = [int((np.linalg.eigvalsh(ex.joint_output_reference(K, r)) > CUT).sum()) for r in [avg] + ENS]
    print(f"    effective ranks (eigenvalues > {CUT:.0e}): average {eff_ranks[0]}, each x {eff_ranks[1:]}; "
          f"effective kappa_E = {kE_eff:.6f}")
    results[name] = {"kappa_E": kE, "kappa_B": kB, "measured_slope_IXE": sE, "measured_slope_P": sP,
                     "linear_coefficient_b": bP, "P0": priv(0.0), "d_star": d_star,
                     "smallest_nonzero_env_eigenvalue": float(small_nonzero),
                     "effective_kappa_E": kE_eff, "effective_ranks_avg_x": eff_ranks,
                     "effective_slope_by_decade": [{"from": hi, "to": lo, "slope": sl} for hi, lo, sl in decade], **det}
    grid = np.concatenate([np.logspace(-10, -2.3, 32), np.linspace(0.006, 0.02, 15)])
    curves[name] = [(d, priv(d)) for d in grid]

# ------------------------------------------------------------------ save
(HERE / "results" / "fragility_results.json").write_text(json.dumps(results, indent=1))
with open(HERE / "results" / "sweep.csv", "w") as f:
    f.write("channel,delta,private_information\n")
    for name, rows in curves.items():
        for d, p in rows:
            f.write(f"{name},{d:.6e},{p:.10f}\n")

# ------------------------------------------------------------------ figure
NAVY, BLUE, ORANGE, GREY = "#12233D", "#1B5FA8", "#B5470B", "#8A93A3"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})
fig, axes = plt.subplots(1, 2, figsize=(15, 5.4))
style = {"paper": (ORANGE, "paper's channel"), "step2_optimum": (BLUE, "Step 2 optimum")}

ax = axes[0]
for name, rows in curves.items():
    col, lab = style[name]
    d = np.array([r[0] for r in rows if r[0] < 5e-3])
    p = np.array([r[1] for r in rows if r[0] < 5e-3])
    x = np.log2(1 / d)
    y = (p - results[name]["P0"]) / d
    k = results[name]["kappa_B"] - results[name]["kappa_E"]
    ax.plot(x, y, "o", color=col, ms=6, label=f"{lab}: numerics")
    xx = np.linspace(x.max() - 8, x.max(), 50)
    ax.plot(xx, k * xx + results[name]["linear_coefficient_b"], "-", color=col, lw=1.8,
            label=rf"{lab}: asymptotic slope $\kappa_B-\kappa_E={k:+.3f}$")
ax.set_xlabel(r"$\log_2(1/\delta)$")
ax.set_ylabel(r"$[P(\delta)-P(0)]\,/\,\delta$")
ax.set_title(r"(a) $P(\delta)-P(0)\approx(\kappa_B-\kappa_E)\,\delta\log_2(1/\delta)$ as $\delta\to0$")
ax.legend(fontsize=10, framealpha=0.95)

ax = axes[1]
ax.axhline(0, color=GREY, lw=1)
for name, rows in curves.items():
    col, lab = style[name]
    d = np.array([0.0] + [r[0] for r in rows])
    p = np.array([results[name]["P0"]] + [r[1] for r in rows])
    ax.plot(d * 1e3, p, "-", color=col, lw=2.5, label=f"{lab} (zero at δ* = {results[name]['d_star']:.4f})")
    ax.plot(results[name]["d_star"] * 1e3, 0, "o", color=col, ms=8)
ax.set_xlim(0, 12)
ax.set_ylim(-0.012, 0.028)
ax.set_xlabel(r"depolarizing weight $\delta$  ($\times10^{-3}$)")
ax.set_ylabel("private information (bits)")
ax.set_title("(b) Infinite initial slope: privacy collapses at δ ≈ 0.5%")
ax.legend(fontsize=10, framealpha=0.95)

fig.tight_layout()
fig.savefig(HERE / "figures" / "fragility.png", dpi=180, facecolor="white")
print("wrote results/fragility_results.json, results/sweep.csv, figures/fragility.png")
