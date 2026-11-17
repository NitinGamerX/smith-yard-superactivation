"""
Step 1 -- exact (symbolic) verification of the PPT structure of the family N_{q,theta}.

Every claim in notes.md is checked here with exact arithmetic in SymPy, in the
same order as the notes:

  [1] the Choi state decomposes as Bell states on the key times shield states   (notes, Eq. 3)
  [2] its partial transpose has the block form                                  (notes, Eq. 6)
  [3] the closed-form spectrum                                                  (notes, Eq. 7)
  [4] the PPT region is the single point (q, theta) = (2 - sqrt2, pi/8)         (notes, Theorem 1)
  [5] with the printed sign of M1, an eigenvalue -(1-q)|sin 2theta|/4 appears   (notes, Corollary 3)
  [6] Bob's states and the environment's states for the paper's ensemble        (notes, Proposition 4)

Run:  python ppt_family_symbolic.py
"""
import sympy as sp

q, t = sp.symbols("q theta", positive=True)
c, s = sp.cos(t), sp.sin(t)
kp = sp.kronecker_product

I2 = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.diag(1, -1)
P0, P1 = sp.diag(1, 0), sp.diag(0, 1)


def ket(*bits):
    v = sp.zeros(2 ** len(bits), 1)
    v[int("".join(map(str, bits)), 2)] = 1
    return v


def proj(v):
    return v * v.H


def is_zero(M):
    return all(sp.simplify(sp.expand_trig(e)) == 0 for e in M)


def kraus(printed_sign=False):
    M0 = sp.diag(c, s)
    M1 = sp.diag(s, c) if printed_sign else sp.diag(s, -c)
    return [sp.sqrt(q / 2) * kp(I2, P0), sp.sqrt(q / 2) * kp(Z, P1), sp.sqrt(q / 4) * kp(Z, Y),
            sp.sqrt(q / 4) * kp(I2, X), sp.sqrt(1 - q) * kp(X, M0), sp.sqrt(1 - q) * kp(Y, M1)]


def choi(K):
    """Normalised Choi state, systems ordered (R1 R2)(B1 B2)."""
    J = sp.zeros(16, 16)
    for Kk in K:
        v = sp.zeros(16, 1)
        for i in range(4):
            e = sp.zeros(4, 1)
            e[i] = 1
            v += kp(e, Kk * e)
        J += v * v.H
    # q is a probability, so sqrt(1-q) is real: tell SymPy so it can simplify v * v^dagger
    return (J / 4).subs(sp.conjugate(sp.sqrt(1 - q)), sp.sqrt(1 - q))


def pt_output(J):
    """Partial transpose on the output (B1 B2)."""
    T = sp.zeros(16, 16)
    for r in range(4):
        for b in range(4):
            for r2 in range(4):
                for b2 in range(4):
                    T[4 * r + b2, 4 * r2 + b] = J[4 * r + b, 4 * r2 + b2]
    return T


# permutation |r1 b1 r2 b2>  ->  |r1 r2 b1 b2>   (key pair first  ->  reference first)
PERM = sp.zeros(16, 16)
for r1 in range(2):
    for b1 in range(2):
        for r2 in range(2):
            for b2 in range(2):
                PERM[8 * r1 + 4 * r2 + 2 * b1 + b2, 8 * r1 + 4 * b1 + 2 * r2 + b2] = 1


def key_shield(Kop, Sop):
    """Operator Kop on the key pair (R1,B1) times Sop on the shield pair (R2,B2), in Choi ordering."""
    return PERM * kp(Kop, Sop) * PERM.T


K = kraus()
J = sp.simplify(choi(K))
JG = pt_output(J)

# ------------------------------------------------------------------ [1] Choi decomposition
phip = (ket(0, 0) + ket(1, 1)) / sp.sqrt(2)
phim = (ket(0, 0) - ket(1, 1)) / sp.sqrt(2)
psip = (ket(0, 1) + ket(1, 0)) / sp.sqrt(2)
psim = (ket(0, 1) - ket(1, 0)) / sp.sqrt(2)
m0 = c * ket(0, 0) + s * ket(1, 1)
m1 = s * ket(0, 0) - c * ket(1, 1)
J_expected = (q / 4 * key_shield(proj(phip), proj(ket(0, 0)))
              + q / 4 * key_shield(proj(phim), proj(ket(1, 1)))
              + q / 4 * key_shield(proj(phim), proj(psim))
              + q / 4 * key_shield(proj(phip), proj(psip))
              + (1 - q) / 2 * key_shield(proj(psip), proj(m0))
              + (1 - q) / 2 * key_shield(proj(psim), proj(m1)))
print("[1] Choi state = Bell(key) x shield decomposition (Eq. 3):", is_zero(J - J_expected))

# ------------------------------------------------------------------ [2] block form of the partial transpose
Pi_e = proj(ket(0, 0)) + proj(ket(1, 1))
Pi_o = proj(ket(0, 1)) + proj(ket(1, 0))
X_e = ket(0, 0) * ket(1, 1).T + ket(1, 1) * ket(0, 0).T
X_o = ket(0, 1) * ket(1, 0).T + ket(1, 0) * ket(0, 1).T
Zt = proj(ket(0, 0)) - proj(ket(1, 1))
JG_expected = (q / 8 * key_shield(Pi_e, sp.eye(4))
               + (1 - q) / 4 * key_shield(X_e, sp.cos(2 * t) * Zt + sp.sin(2 * t) * X_o)
               + (1 - q) / 4 * key_shield(Pi_o, Pi_e)
               + q / 8 * key_shield(X_o, Zt + X_e))
print("[2] partial transpose = block form (Eq. 6):              ", is_zero(JG - JG_expected))

# ------------------------------------------------------------------ [3] spectrum
def blocks(M):
    """Index sets of the independent blocks of M (connected components of its non-zero pattern)."""
    n, seen, out = M.shape[0], set(), []
    for i in range(n):
        if i in seen:
            continue
        stack, comp = [i], []
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            comp.append(u)
            stack += [v for v in range(n) if M[u, v] != 0 or M[v, u] != 0]
        out.append(sorted(comp))
    return out


def spectrum(M):
    """All eigenvalues of M with multiplicity, computed block by block."""
    evs = []
    for b in blocks(M):
        for ev, mult in M.extract(b, b).eigenvals().items():
            evs += [sp.simplify(ev)] * mult
    return evs


def same_multiset(xs, ys):
    ys = list(ys)
    for x in xs:
        for k, y in enumerate(ys):
            if sp.simplify(sp.expand_trig(x - y)) == 0:
                ys.pop(k)
                break
        else:
            return False
    return not ys


a = (1 - q) / 4
claimed = ([q / 8 + a * sp.cos(2 * t), q / 8 - a * sp.cos(2 * t)] * 2
           + [q / 8 + a * sp.sin(2 * t), q / 8 - a * sp.sin(2 * t)] * 2
           + [a + sp.sqrt(2) * q / 8, a - sp.sqrt(2) * q / 8] * 2 + [sp.S.Zero] * 4)
print("[3] block sizes of the partial transpose:", sorted(len(b) for b in blocks(JG)))
print("    spectrum equals Eq. (7), with multiplicities:          ", same_multiset(spectrum(JG), claimed))

# ------------------------------------------------------------------ [4] PPT region
m = sp.symbols("m", positive=True)              # m = max(|cos 2t|, |sin 2t|) >= 1/sqrt2
q_low = 2 * m / (1 + 2 * m)                     # from q/8 >= (1-q) m / 4
q_up = sp.solve(sp.Eq(a, sp.sqrt(2) * q / 8), q)[0]
print("[4] upper bound from the K_odd block:  q <=", sp.nsimplify(sp.radsimp(q_up)), "=", sp.N(q_up, 8))
print("    lower bound q_low(m) = 2m/(1+2m) is increasing in m:", sp.simplify(sp.diff(q_low, m)) > 0 or sp.diff(q_low, m))
m_star = sp.solve(sp.Eq(q_low, q_up), m)
print("    q_low(m) = q_up only at m =", m_star, " (= 1/sqrt2, the minimum of m, reached iff theta = pi/8 mod pi/4)")
paper = {q: 2 - sp.sqrt(2), t: sp.pi / 8}
print("    eigenvalues at the paper's point:", sorted(set(sp.nsimplify(sp.simplify(ev.subs(paper))) for ev in claimed)))

# ------------------------------------------------------------------ [5] printed sign of M1
JGp = pt_output(sp.simplify(choi(kraus(printed_sign=True))))
ev_printed = spectrum(JGp)
target = -(1 - q) * sp.sin(2 * t) / 4
print("[5] printed sign: -(1-q) sin(2 theta)/4 is an eigenvalue:   ",
      any(sp.simplify(sp.expand_trig(e - target)) == 0 for e in ev_printed))
print("    its value at the paper's point:", sp.nsimplify(sp.simplify(target.subs(paper))), "=", sp.N(target.subs(paper), 8))

# ------------------------------------------------------------------ [6] Bob's and the environment's states
def apply(K, rho):
    out = sum((Kk * rho * Kk.H for Kk in K), sp.zeros(4, 4))
    return sp.simplify(out.subs(sp.conjugate(sp.sqrt(1 - q)), sp.sqrt(1 - q)))


def complement(K, rho):
    E = sp.Matrix(len(K), len(K), lambda k, l: (K[k] * rho * K[l].H).trace())
    return sp.simplify(E.subs(sp.conjugate(sp.sqrt(1 - q)), sp.sqrt(1 - q)))


rho = [kp(proj(ket(x)), I2 / 2) for x in (0, 1)]
B_expected = [kp(q * proj(ket(x)) + (1 - q) * proj(ket(1 - x)), I2 / 2) for x in (0, 1)]
print("[6] Bob's states are (q|x><x| + (1-q)|1-x><1-x|) (x) I/2:  ",
      all(is_zero(apply(K, rho[x]) - B_expected[x]) for x in (0, 1)))
print("    environment's states are identical for x = 0, 1:           ",
      is_zero(complement(K, rho[0]) - complement(K, rho[1])))
