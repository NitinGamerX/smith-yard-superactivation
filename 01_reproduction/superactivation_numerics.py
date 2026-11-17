"""
Numerical reproduction of Smith & Yard, "Quantum Communication With Zero-Capacity Channels"
(Science 321, 1812 (2008); arXiv:0807.4935), supporting material.

Builds the 4-dimensional Horodecki channel N_H from its six Kraus operators and checks:
  1. Kraus completeness
  2. Choi state: positivity, PPT-ness, rank (minimal environment dimension)
  3. Private information of the paper's ensemble, and the 1 - h(q) bound
  4. Coherent information of N_H on random inputs (should never be > 0)
  5. Direct computation of I_c(N_H (x) A_e, rho^{AC}) vs 1/2 [I(X;B) - I(X;E)]
  6. Erasure-probability sweep: I_c = (1-eps) H(X|E) - eps H(X|B)
  7. The "lazy" purification without disjoint supports
  8. Non-convexity threshold p < I_c / (c + I_c)
  9. A numerical search for better inputs rho^{AC}
 10. Exact two-copy non-convexity term I_c(N_H (x) N_H, rho^{AC})
 11. PPT test around (q, theta) = (2 - sqrt2, pi/8) in the family N_{q,theta}
 12. Depolarizing-noise sweep N_delta = (1 - delta) N_H + delta D
Conventions: tensor order A1 (key) then A2 (shield); log base 2.
"""
import numpy as np
from numpy.linalg import eigvalsh
from scipy.optimize import minimize

rng = np.random.default_rng(0)

# ---------- basic objects ----------
I2 = np.eye(2, dtype=complex)
Xp = np.array([[0, 1], [1, 0]], dtype=complex)
Yp = np.array([[0, -1j], [1j, 0]], dtype=complex)
Zp = np.diag([1, -1]).astype(complex)
P0 = np.diag([1, 0]).astype(complex)
P1 = np.diag([0, 1]).astype(complex)


def H(rho):
    """von Neumann entropy in bits."""
    w = eigvalsh((rho + rho.conj().T) / 2)
    w = w[w > 1e-13]
    return float(-(w * np.log2(w)).sum())


def h(p):
    return H(np.diag([p, 1 - p]))


def ptrace(rho, dims, keep):
    """Partial trace keeping subsystems in `keep` (list of indices)."""
    n = len(dims)
    r = rho.reshape(dims + dims)
    for i in sorted([i for i in range(n) if i not in keep], reverse=True):
        r = np.trace(r, axis1=i, axis2=i + r.ndim // 2)
    d = int(np.prod([dims[i] for i in keep]))
    return r.reshape(d, d)


def apply(kraus, rho):
    return sum(K @ rho @ K.conj().T for K in kraus)


def complement(kraus, rho):
    k = len(kraus)
    return np.array([[np.trace(kraus[a] @ rho @ kraus[b].conj().T) for b in range(k)] for a in range(k)])


# ---------- the paper's channel ----------
s2 = np.sqrt(2)
q = s2 / (1 + s2)
M0 = 0.5 * np.diag([np.sqrt(2 + s2), np.sqrt(2 - s2)]).astype(complex)
M1_PRINTED = 0.5 * np.diag([np.sqrt(2 - s2), np.sqrt(2 + s2)]).astype(complex)
M1 = 0.5 * np.diag([np.sqrt(2 - s2), -np.sqrt(2 + s2)]).astype(complex)  # sign-corrected (see qitensor docs)
KRAUS = [
    np.sqrt(q / 2) * np.kron(I2, P0),
    np.sqrt(q / 2) * np.kron(Zp, P1),
    np.sqrt(q / 4) * np.kron(Zp, Yp),
    np.sqrt(q / 4) * np.kron(I2, Xp),
    np.sqrt(1 - q) * np.kron(Xp, M0),
    np.sqrt(1 - q) * np.kron(Yp, M1),
]
dA, dE = 4, 6
V_N = np.zeros((dA, dE, dA), dtype=complex)  # V_N[b, e, a]
for k, K in enumerate(KRAUS):
    V_N[:, k, :] = K


def erasure_isometry(d):
    """50% erasure: C (dim d) -> D (dim d+1) x F (dim d+1); index d is the erasure flag."""
    V = np.zeros((d + 1, d + 1, d), dtype=complex)
    for c in range(d):
        V[c, d, c] += 1 / np.sqrt(2)
        V[d, c, c] += 1 / np.sqrt(2)
    return V


print("=" * 70)
print(f"q = sqrt2/(1+sqrt2) = {q:.6f}   (2 - sqrt2 = {2 - s2:.6f})")

# 1. completeness
comp = sum(K.conj().T @ K for K in KRAUS)
print(f"[1] Kraus completeness error  ||sum K^dag K - I|| = {np.abs(comp - np.eye(4)).max():.2e}")

# 2. Choi state
J = np.zeros((16, 16), dtype=complex)
for i in range(4):
    for j in range(4):
        Eij = np.zeros((4, 4), dtype=complex)
        Eij[i, j] = 1
        J += np.kron(Eij, apply(KRAUS, Eij)) / 4
JTB = J.reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)
ev, evTB = eigvalsh(J), eigvalsh(JTB)
rankJ = int((ev > 1e-10).sum())
print(f"[2] Choi: min eig = {ev.min():.2e}, min eig of partial transpose = {evTB.min():.2e}, rank = {rankJ}")
print(f"    -> channel is {'PPT' if evTB.min() > -1e-10 else 'NOT PPT'}; minimal environment dimension = {rankJ}")
print(f"    Choi entropy H(RB) = H(E) at max-mixed input = {H(J):.6f}")
_Kp = KRAUS[:5] + [np.sqrt(1 - q) * np.kron(Yp, M1_PRINTED)]
_Jp = sum(np.kron(np.eye(4)[:, [i]] @ np.eye(4)[[j], :], apply(_Kp, np.eye(4)[:, [i]] @ np.eye(4)[[j], :])) / 4
          for i in range(4) for j in range(4))
_ptp = eigvalsh(_Jp.reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)).min()
print(f"    [as printed in the paper, M1 without minus sign: min eig of partial transpose = {_ptp:.4f} -> NOT PPT]")

# 3. private information of the paper's ensemble
rho_x = [np.kron(np.diag([1 - x, x]).astype(complex), I2 / 2) for x in (0, 1)]
B_x = [apply(KRAUS, r) for r in rho_x]
E_x = [complement(KRAUS, r) for r in rho_x]
IXB = H((B_x[0] + B_x[1]) / 2) - (H(B_x[0]) + H(B_x[1])) / 2
IXE = H((E_x[0] + E_x[1]) / 2) - (H(E_x[0]) + H(E_x[1])) / 2
HXgB, HXgE = 1 - IXB, 1 - IXE
priv = IXB - IXE
key_bob = [ptrace(Bx, [2, 2], [0]).real.diagonal() for Bx in B_x]
print(f"[3] Ensemble rho_x = |x><x| (x) I/2:")
print(f"    Bob's key qubit (Z basis) for x=0: {key_bob[0]}, x=1: {key_bob[1]}   (BSC with flip 1-q = {1 - q:.6f})")
print(f"    I(X;B) = {IXB:.6f}   I(X;E) = {IXE:.6f}")
print(f"    H(X|B) = {HXgB:.6f}   H(X|E) = {HXgE:.6f}")
print(f"    private info I(X;B)-I(X;E) = {priv:.6f}")
print(f"    1 - h(q) = {1 - h(q):.6f}   (printed formula 1 + h(q) = {1 + h(q):.6f} -- typo)")

# 4. coherent information of N_H alone on random inputs
def Ic_single(rho):
    return H(apply(KRAUS, rho)) - H(complement(KRAUS, rho))

best = -np.inf
for _ in range(20000):
    r = int(rng.integers(1, 5))
    G = rng.normal(size=(4, r)) + 1j * rng.normal(size=(4, r))
    rho = G @ G.conj().T
    rho /= np.trace(rho)
    best = max(best, Ic_single(rho))
print(f"[4] max I_c(N_H, rho) over 20000 random inputs = {best:.6f}   (I_c at I/4 = {Ic_single(np.eye(4) / 4):.6f})")

# 5. direct computation for the combined channel
def Ic_combined_from_pure(psi, d_ref, dC, eps=0.5):
    """psi[r, a, c] pure state; A -> N_H, C -> erasure(eps). Returns H(Bob) - H(Eve)."""
    out = np.einsum('bea,rac->rbec', V_N, psi)  # state on R B E C
    rBC = np.einsum('rbec,rxey->bcxy', out, out.conj()).reshape(dA * dC, dA * dC)
    rEC = np.einsum('rbec,rbfy->ecfy', out, out.conj()).reshape(dE * dC, dE * dC)
    rB = np.einsum('rbec,rxec->bx', out, out.conj())
    rE = np.einsum('rbec,rbfc->ef', out, out.conj())
    return (1 - eps) * (H(rBC) - H(rE)) + eps * (H(rB) - H(rEC))


psi = np.zeros((2, 4, 4), dtype=complex)  # [x, a=(a1,a2), c=(c1,c2)]
for x in (0, 1):
    for s in (0, 1):
        psi[x, 2 * x + s, 2 * x + s] = 0.5  # (1/sqrt2) * (1/sqrt2) from phi+
Ic_branch = Ic_combined_from_pure(psi, 2, 4)

# fully explicit version with erasure Stinespring, as a check on the branch formula
VE = erasure_isometry(4)
full = np.einsum('bea,dfc,xac->xbedf', V_N, VE, psi)
rBD = np.einsum('xbedf,xyezf->bdyz', full, full.conj()).reshape(20, 20)
rEF = np.einsum('xbedf,xbgdh->efgh', full, full.conj()).reshape(30, 30)
Ic_full = H(rBD) - H(rEF)
print(f"[5] I_c(N_H (x) A_e, rho^AC): explicit Stinespring = {Ic_full:.6f}, branch formula = {Ic_branch:.6f}")
print(f"    1/2 [I(X;B) - I(X;E)] = {priv / 2:.6f}    1/2 (1 - h(q)) = {(1 - h(q)) / 2:.6f}")

# 6. erasure-probability sweep
eps_star = HXgE / (HXgE + HXgB)
print(f"[6] I_c(eps) = (1-eps) H(X|E) - eps H(X|B) > 0  iff  eps < {eps_star:.6f}")
for e in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
    print(f"    eps = {e:.2f}: formula = {(1 - e) * HXgE - e * HXgB:+.6f}, direct = {Ic_combined_from_pure(psi, 2, 4, e):+.6f}")

# 7. lazy purification (drop C1; only C2 goes through a 2-dim erasure)
psi_lazy = np.zeros((2, 4, 2), dtype=complex)
for x in (0, 1):
    for s in (0, 1):
        psi_lazy[x, 2 * x + s, s] = 0.5
print(f"[7] lazy purification (no disjoint supports): I_c = {Ic_combined_from_pure(psi_lazy, 2, 2):.6f}")

# 8. non-convexity threshold
for c, label in ((np.log2(6), "c = log2 6 (paper)"), (np.log2(rankJ), f"c = log2 {rankJ} (minimal env)")):
    print(f"[8] {label}: p < I/(c+I) = {Ic_full / (c + Ic_full):.6f}")

# 9. numerical search over inputs rho^{AC} (C four-dimensional, reference dim r)
def neg_Ic(v, r):
    z = v[: 16 * r] + 1j * v[16 * r:]
    z /= np.linalg.norm(z)
    return -Ic_combined_from_pure(z.reshape(r, 4, 4), r, 4)


r = 4
results = []
seeds = [np.concatenate([np.pad(psi, ((0, r - 2), (0, 0), (0, 0))).ravel().real,
                         np.pad(psi, ((0, r - 2), (0, 0), (0, 0))).ravel().imag])]
seeds[0] = seeds[0] + 1e-3 * rng.normal(size=seeds[0].size)
seeds += [rng.normal(size=32 * r) for _ in range(5)]
for s in seeds:
    res = minimize(neg_Ic, s, args=(r,), method="L-BFGS-B", options={"maxiter": 400})
    results.append(-res.fun)
print(f"[9] best I_c(N_H (x) A_e^(4)) found by local search (6 starts, reference dim {r}):")
print("    " + ", ".join(f"{v:.6f}" for v in results))
print(f"    best = {max(results):.6f}   vs paper's state {Ic_full:.6f}")
# 10. exact two-copy non-convexity term I_c(N_H (x) N_H, rho^{AC})
out_NH2 = np.einsum('bea,dfc,xac->xbedf', V_N, V_N, psi)
rB_NH2 = np.einsum('xbedf,xyezf->bdyz', out_NH2, out_NH2.conj()).reshape(16, 16)
rE_NH2 = np.einsum('xbedf,xbgdh->efgh', out_NH2, out_NH2.conj()).reshape(36, 36)
Ic_NH2 = H(rB_NH2) - H(rE_NH2)
p_exact = 2 * Ic_full / (2 * Ic_full - Ic_NH2)
print(f"[10] exact I_c(N_H (x) N_H, rho^AC) = {Ic_NH2:.6f}  ->  non-convexity for p < {p_exact:.6f}")


# 11. family N_{q,theta}: M0 = diag(cos, sin), M1 = diag(sin, -cos); paper: (2 - sqrt2, pi/8)
def min_pt_eig(q_val, th):
    c, s = np.cos(th), np.sin(th)
    Ks = [
        np.sqrt(q_val / 2) * np.kron(I2, P0),
        np.sqrt(q_val / 2) * np.kron(Zp, P1),
        np.sqrt(q_val / 4) * np.kron(Zp, Yp),
        np.sqrt(q_val / 4) * np.kron(I2, Xp),
        np.sqrt(1 - q_val) * np.kron(Xp, np.diag([c, s]).astype(complex)),
        np.sqrt(1 - q_val) * np.kron(Yp, np.diag([s, -c]).astype(complex)),
    ]
    J_fam = sum(np.kron(np.eye(4)[:, [i]] @ np.eye(4)[[j], :],
                        apply(Ks, np.eye(4)[:, [i]] @ np.eye(4)[[j], :])) / 4
                for i in range(4) for j in range(4))
    return eigvalsh(J_fam.reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)).min()


th0 = np.pi / 8
print("[11] min eig of J^TB when perturbing (q, theta) around (2 - sqrt2, pi/8):")
for dq, dth in ((0, 0), (1e-3, 0), (-1e-3, 0), (0, 1e-3), (0, -1e-3)):
    print(f"     dq = {dq:+.0e}, dtheta = {dth:+.0e}: {min_pt_eig(q + dq, th0 + dth):+.2e}")

# 12. depolarizing noise N_delta = (1 - delta) N_H + delta D; Eve holds the full environment
D_KRAUS = [np.kron(Pa, Pb) / 4 for Pa in (I2, Xp, Yp, Zp) for Pb in (I2, Xp, Yp, Zp)]
print("[12] depolarizing-noise sweep (paper's ensemble):")
for delta in (0.0, 0.002, 0.005, 0.010):
    K_noisy = [np.sqrt(1 - delta) * K for K in KRAUS] + [np.sqrt(delta) * K for K in D_KRAUS]
    Bx_d = [apply(K_noisy, r) for r in rho_x]
    Ex_d = [complement(K_noisy, r) for r in rho_x]
    ixb = H((Bx_d[0] + Bx_d[1]) / 2) - (H(Bx_d[0]) + H(Bx_d[1])) / 2
    ixe = H((Ex_d[0] + Ex_d[1]) / 2) - (H(Ex_d[0]) + H(Ex_d[1])) / 2
    print(f"     delta = {delta:.3f}: I(X;B) = {ixb:.6f}, I(X;E) = {ixe:.6f}, "
          f"1/2[I(X;B)-I(X;E)] = {(ixb - ixe) / 2:+.6f}")
print("=" * 70)
