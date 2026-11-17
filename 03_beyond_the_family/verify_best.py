"""
Step 2 -- independent verification of the certified optimal channels.

For the saved channels at margins eta = 0 and eta = 1e-3 (results/best_kraus_eta*.npy),
and for the paper's channel as a reference, this checks from scratch:
  [1] Kraus completeness;
  [2] the Choi state has a Bell-diagonal key, and Theorem 2's block formula gives its
      partial-transpose spectrum exactly; the smallest eigenvalue (the PPT margin);
  [3] I(X;B), I(X;E) and the private information for the paper's ensemble;
  [4] the coherent information of (channel) (x) (4-dim 50% erasure) on the paper's input,
      computed DIRECTLY from both Stinespring isometries, compared with half the private info;
  [5] coherent information of the channel alone over random inputs (must never be > 0).
It uses only common/qtools.py, not the search code.

Run:  python verify_best.py
"""
import pathlib
import sys

import numpy as np
from numpy.linalg import eigvalsh

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
rng = np.random.default_rng(7)


def ket(bits):
    v = np.zeros(4)
    v[int(bits, 2)] = 1
    return v


BELL = {"phi+": (ket("00") + ket("11")) / np.sqrt(2), "phi-": (ket("00") - ket("11")) / np.sqrt(2),
        "psi+": (ket("01") + ket("10")) / np.sqrt(2), "psi-": (ket("01") - ket("10")) / np.sqrt(2)}
# Choi ordering is (R1 R2 B1 B2); regroup as key pair (R1 B1) and shield pair (R2 B2)
PERM = np.zeros((16, 16))
for r1 in range(2):
    for b1 in range(2):
        for r2 in range(2):
            for b2 in range(2):
                PERM[8 * r1 + 4 * r2 + 2 * b1 + b2, 8 * r1 + 4 * b1 + 2 * r2 + b2] = 1


def pt2(M):
    """Partial transpose on the second qubit of a two-qubit operator."""
    return M.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def theorem2_check(kraus):
    J_ks = PERM.T @ qt.choi(kraus) @ PERM                     # key (x) shield ordering
    blk = {k: np.kron(v.reshape(4, 1), np.eye(4)) for k, v in BELL.items()}  # |beta>_key (x) I_shield
    S = {k: blk[k].T @ J_ks @ blk[k] for k in BELL}            # p_beta sigma_beta
    off = max(np.abs(blk[a].T @ J_ks @ blk[b]).max() for a in BELL for b in BELL if a != b)
    A_phi, D_phi = S["phi+"] + S["phi-"], S["phi+"] - S["phi-"]
    A_psi, D_psi = S["psi+"] + S["psi-"], S["psi+"] - S["psi-"]
    pred = np.sort(np.concatenate([eigvalsh(pt2(A_phi) + sg * pt2(D_psi)) / 2 for sg in (1, -1)]
                                  + [eigvalsh(pt2(A_psi) + sg * pt2(D_phi)) / 2 for sg in (1, -1)]))
    direct = np.sort(eigvalsh(qt.partial_transpose_output(qt.choi(kraus), 4, 4)))
    return off, np.abs(pred - direct).max(), direct.min()


def stinespring(kraus):
    """V[b, e, a] = (K_e)_{b a}."""
    return np.stack(kraus, axis=1)


def erasure_isometry(d):
    V = np.zeros((d + 1, d + 1, d), dtype=complex)
    for c in range(d):
        V[c, d, c] += 1 / np.sqrt(2)
        V[d, c, c] += 1 / np.sqrt(2)
    return V


def coherent_info_with_erasure(kraus, psi):
    """I_c(N (x) A_e) on the pure input psi[x, a, c], from both Stinespring isometries explicitly."""
    VN, VE = stinespring(kraus), erasure_isometry(psi.shape[2])
    full = np.einsum("bea,dfc,xac->xbedf", VN, VE, psi)
    nb, ne, nd, nf = full.shape[1:]
    rho_bob = np.einsum("xbedf,xyezf->bdyz", full, full.conj()).reshape(nb * nd, nb * nd)
    rho_env = np.einsum("xbedf,xbgdh->efgh", full, full.conj()).reshape(ne * nf, ne * nf)
    return qt.entropy(rho_bob) - qt.entropy(rho_env)


# the paper's purified input: (|000> + |111>)_{X A1 C1} (x) phi+_{A2 C2} / sqrt2
PSI = np.zeros((2, 4, 4), dtype=complex)
for x in (0, 1):
    for s in (0, 1):
        PSI[x, 2 * x + s, 2 * x + s] = 0.5

channels = {"paper": qt.family_kraus(qt.Q_PAPER, qt.THETA_PAPER),
            "optimum, eta = 0": list(np.load(HERE / "results" / "best_kraus_eta0.0e+00.npy")),
            "optimum, eta = 1e-3": list(np.load(HERE / "results" / "best_kraus_eta1.0e-03.npy"))}

for name, K in channels.items():
    print(f"=== {name}  ({len(K)} Kraus operators)")
    comp = np.abs(sum(k.conj().T @ k for k in K) - np.eye(4)).max()
    print(f"[1] completeness error: {comp:.1e}")
    off, err, margin = theorem2_check(K)
    print(f"[2] key off-diagonal Bell blocks: {off:.1e} (Bell-diagonal key); "
          f"Theorem 2 vs direct spectrum: {err:.1e}; PPT margin = {margin:.3e}")
    ixb, ixe = qt.private_information(K, qt.paper_ensemble())
    print(f"[3] I(X;B) = {ixb:.6f}, I(X;E) = {ixe:.6f}, private information = {ixb - ixe:.6f}")
    ic = coherent_info_with_erasure(K, PSI)
    print(f"[4] I_c(channel (x) A_e) directly = {ic:.6f};  half the private information = {(ixb - ixe) / 2:.6f}")
    best = -np.inf
    for _ in range(3000):
        r = int(rng.integers(1, 5))
        G = rng.normal(size=(4, r)) + 1j * rng.normal(size=(4, r))
        rho = G @ G.conj().T / np.trace(G @ G.conj().T)
        best = max(best, qt.entropy(qt.apply(K, rho)) - qt.entropy(qt.complement(K, rho)))
    print(f"[5] max coherent information of the channel alone, 3000 random inputs: {best:.2e}")
