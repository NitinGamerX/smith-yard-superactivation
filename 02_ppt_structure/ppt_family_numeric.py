"""
Step 1 -- numerical cross-check of the PPT structure theorem, and the figure.

Independently of the symbolic script, this checks with floating-point numerics that
  [1] the closed-form spectrum (notes, Eq. 7) matches direct diagonalisation;
  [2] on a fine (q, theta) grid, the channel is PPT only next to (2 - sqrt2, pi/8);
  [3] every member of the family is private for the paper's ensemble:
      I(X;E) = 0 and I(X;B) = 1 - h(q);
and draws figures/ppt_region.png.

Run:  python ppt_family_numeric.py
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.linalg import eigvalsh

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
rng = np.random.default_rng(1)


def closed_form_spectrum(q, t):
    a = (1 - q) / 4
    ev = []
    for g in (np.cos(2 * t), np.sin(2 * t)):
        ev += [q / 8 + a * g, q / 8 - a * g] * 2
    ev += [a + np.sqrt(2) * q / 8, a - np.sqrt(2) * q / 8] * 2 + [0.0] * 4
    return np.sort(ev)


def closed_form_min(q, t):
    a = (1 - q) / 4
    m = np.maximum(np.abs(np.cos(2 * t)), np.abs(np.sin(2 * t)))
    return np.minimum(q / 8 - a * m, a - np.sqrt(2) * q / 8)


# ------------------------------------------------------------------ [1]
err = 0.0
for _ in range(500):
    q, t = rng.uniform(0, 1), rng.uniform(0, np.pi)
    J = qt.choi(qt.family_kraus(q, t))
    numeric = np.sort(eigvalsh(qt.partial_transpose_output(J, 4, 4)))
    err = max(err, np.abs(numeric - closed_form_spectrum(q, t)).max())
print(f"[1] max |numeric - closed form| over 500 random (q, theta): {err:.1e}")

# ------------------------------------------------------------------ [2]
qs = np.linspace(0.01, 0.99, 981)
ts = np.linspace(0, np.pi / 2, 721)
QQ, TT = np.meshgrid(qs, ts, indexing="ij")
MIN = closed_form_min(QQ, TT)
ppt = MIN > -1e-12
print(f"[2] grid points that are PPT: {ppt.sum()} of {ppt.size}"
      "  (expected: the PPT set is a single point, which a grid misses)")
for i, j in zip(*np.nonzero(ppt)):
    print(f"    q = {qs[i]:.4f}, theta/pi = {ts[j] / np.pi:.4f}")
print(f"    (paper: q = {qt.Q_PAPER:.4f}, theta/pi = 0.1250; also theta/pi = 0.3750 by symmetry)")
d = 1e-6
print(f"    min eigenvalue at the paper's point: {qt.min_pt_eigenvalue(qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER)):.1e}")
for dq, dt in ((d, 0), (-d, 0), (0, d), (0, -d), (d, d), (-d, d)):
    v = qt.min_pt_eigenvalue(qt.family_kraus(qt.Q_PAPER + dq, qt.THETA_PAPER + dt))
    print(f"    perturbed by (dq, dtheta) = ({dq:+.0e}, {dt:+.0e}): {v:+.2e}")

# ------------------------------------------------------------------ [3]
worst_E, worst_B = 0.0, 0.0
for _ in range(200):
    q, t = rng.uniform(0.02, 0.98), rng.uniform(0, np.pi)
    ixb, ixe = qt.private_information(qt.family_kraus(q, t), qt.paper_ensemble())
    worst_E = max(worst_E, abs(ixe))
    worst_B = max(worst_B, abs(ixb - (1 - qt.h2(q))))
print(f"[3] over 200 random members: max |I(X;E)| = {worst_E:.1e}, max |I(X;B) - (1 - h(q))| = {worst_B:.1e}")
print(f"    private information at the PPT point: 1 - h(2 - sqrt2) = {1 - qt.h2(qt.Q_PAPER):.6f}")

# ------------------------------------------------------------------ figure
NAVY, BLUE, ORANGE, PAPER_BG = "#12233D", "#1B5FA8", "#B5470B", "#F6F3EC"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
                     "xtick.color": NAVY, "ytick.color": NAVY, "text.color": NAVY})
fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))

# (a) the two constraints
ax = axes[0]
tt = np.linspace(0, np.pi / 2, 1000)
m = np.maximum(np.abs(np.cos(2 * tt)), np.abs(np.sin(2 * tt)))
q_low = 2 * m / (1 + 2 * m)
ax.fill_between(tt / np.pi, q_low, 1, color=BLUE, alpha=0.15, label=r"$K_{\rm even}$ block $\geq 0$: $q \geq \frac{2m}{1+2m}$")
ax.fill_between(tt / np.pi, 0, qt.Q_PAPER, color=ORANGE, alpha=0.15, label=r"$K_{\rm odd}$ block $\geq 0$: $q \leq 2-\sqrt{2}$")
ax.plot(tt / np.pi, q_low, color=BLUE, lw=2)
ax.axhline(qt.Q_PAPER, color=ORANGE, lw=2)
ax.plot([0.125, 0.375], [qt.Q_PAPER] * 2, "o", color=NAVY, ms=9, zorder=5, label="PPT points")
ax.set_xlabel(r"$\theta/\pi$")
ax.set_ylabel(r"$q$")
ax.set_ylim(0.3, 0.9)
ax.set_xlim(0, 0.5)
ax.set_title("(a) The two PPT constraints meet at one point")
ax.legend(loc="upper center", fontsize=10, framealpha=0.95)

# (b) smallest eigenvalue map
ax = axes[1]
im = ax.pcolormesh(TT / np.pi, QQ, MIN, cmap="Oranges_r", vmin=MIN.min(), vmax=0, shading="auto")
cs = ax.contour(TT / np.pi, QQ, MIN, levels=[-0.02, -0.01, -0.005], colors=NAVY, linewidths=0.9)
ax.clabel(cs, fmt="%.3f", fontsize=9)
ax.plot([0.125, 0.375], [qt.Q_PAPER] * 2, "o", color=NAVY, ms=9)
ax.set_xlabel(r"$\theta/\pi$")
ax.set_ylabel(r"$q$")
ax.set_title(r"(b) Smallest eigenvalue of $J^{T_B}$: never positive")
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="0 = PPT boundary")

# (c) privacy is everywhere, PPT is not
ax = axes[2]
qq = np.linspace(0.001, 0.999, 999)
priv = 1 - np.array([qt.h2(x) for x in qq])
ax.plot(qq, priv, color=BLUE, lw=2.5, label=r"$I(X;B)-I(X;E) = 1-h(q)$")
ax.plot([qt.Q_PAPER], [1 - qt.h2(qt.Q_PAPER)], "o", color=ORANGE, ms=10, zorder=5,
        label=rf"only PPT value: $q=2-\sqrt{{2}}$, rate $={1 - qt.h2(qt.Q_PAPER):.4f}$")
ax.set_xlabel(r"$q$")
ax.set_ylabel("private information (bits)")
ax.set_title("(c) Every member is private; only one is PPT")
ax.legend(loc="upper center", fontsize=10, framealpha=0.95)

for ax in axes:
    ax.set_facecolor("white")
fig.patch.set_facecolor("white")
fig.tight_layout()
out = HERE / "figures" / "ppt_region.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=180)
print(f"figure written to {out.relative_to(HERE)}")
