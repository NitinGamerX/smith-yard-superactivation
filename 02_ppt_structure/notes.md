# Step 1 · The PPT structure of the paper's channel family

## Summary

The paper's four-dimensional Horodecki channel is one member of a natural
two-parameter family $\mathcal{N}_{q,\theta}$. We compute the spectrum of the
partially transposed Choi matrix of **every** member in closed form, and prove:

> **Theorem 1.** $\mathcal{N}_{q,\theta}$ is PPT if and only if
> $q = 2-\sqrt2$ and $\theta \equiv \pi/8 \pmod{\pi/4}$.

So the paper's channel is an isolated PPT point of its family, and the value
$q = \sqrt2/(1+\sqrt2) = 2-\sqrt2$ is not a choice: it is the unique value at
which two competing positivity constraints can both hold. At the same time,
**every** member of the family is perfectly private for the paper's ensemble
(Proposition 4), with private information $1-h(q)$. Privacy is available
everywhere; PPT is what is scarce, and it pins $q$ close to $1/2$, where the
private information is small.

Every equation below is verified exactly in `ppt_family_symbolic.py` (checks
[1]–[6]) and numerically in `ppt_family_numeric.py`.

---

## 1. The family

With $c = \cos\theta$, $s = \sin\theta$, $M_0 = \mathrm{diag}(c,s)$ and
$M_1 = \mathrm{diag}(s,-c)$, the channel $\mathcal{N}_{q,\theta}$ on a key qubit
$A_1$ and a shield qubit $A_2$ has Kraus operators

$$
\sqrt{\tfrac q2}\, I\otimes|0\rangle\langle 0|,\quad
\sqrt{\tfrac q2}\, Z\otimes|1\rangle\langle 1|,\quad
\sqrt{\tfrac q4}\, Z\otimes Y,\quad
\sqrt{\tfrac q4}\, I\otimes X,\quad
\sqrt{1-q}\, X\otimes M_0,\quad
\sqrt{1-q}\, Y\otimes M_1 . \tag{1}
$$

The paper's channel is $(q,\theta) = (2-\sqrt2,\ \pi/8)$, since
$\tfrac12\sqrt{2\pm\sqrt2} = \cos\tfrac\pi8, \sin\tfrac\pi8$. Completeness holds
for all $(q,\theta)$ because $M_0^2+M_1^2 = I$. The first four operators leave
the key bit unflipped (total weight $q$); the last two flip it (weight $1-q$).

## 2. The Choi state

Let $|\Phi\rangle = \tfrac12\sum_{i}|ii\rangle$ on reference $R=R_1R_2$ and input
$A=A_1A_2$. It factorises as $|\phi^+\rangle_{R_1A_1}\otimes|\phi^+\rangle_{R_2A_2}$,
and every Kraus operator has product form $\sqrt{w}\,a\otimes b$. Hence each term
of the Choi state $J = \sum_k (I\otimes N_k)\,\Phi\,(I\otimes N_k)^\dagger$ is a
product of a **key** part on $(R_1,B_1)$ and a **shield** part on $(R_2,B_2)$:

$$
(I\otimes a\otimes b)\,|\Phi\rangle = (I\otimes a)|\phi^+\rangle_{R_1B_1}\ \otimes\ (I\otimes b)|\phi^+\rangle_{R_2B_2}. \tag{2}
$$

Using $(I\otimes a)|\phi^+\rangle = |\phi^+\rangle, |\phi^-\rangle, |\psi^+\rangle, i|\psi^-\rangle$
for $a = I, Z, X, Y$, and the shield vectors
$(I\otimes P_0)|\phi^+\rangle = |00\rangle/\sqrt2$,
$(I\otimes P_1)|\phi^+\rangle = |11\rangle/\sqrt2$,
$(I\otimes M_0)|\phi^+\rangle = |m_0\rangle/\sqrt2$,
$(I\otimes M_1)|\phi^+\rangle = |m_1\rangle/\sqrt2$, with
$|m_0\rangle = c|00\rangle + s|11\rangle$ and $|m_1\rangle = s|00\rangle - c|11\rangle$:

$$
\begin{aligned}
J \;=\;& \tfrac q4\,\phi^+\otimes|00\rangle\langle00| \;+\; \tfrac q4\,\phi^-\otimes|11\rangle\langle11|
\;+\; \tfrac q4\,\phi^-\otimes\psi^- \;+\; \tfrac q4\,\phi^+\otimes\psi^+ \\
&+\; \tfrac{1-q}2\,\psi^+\otimes|m_0\rangle\langle m_0| \;+\; \tfrac{1-q}2\,\psi^-\otimes|m_1\rangle\langle m_1| ,
\end{aligned} \tag{3}
$$

where the first factor is the key pair and $\phi^\pm, \psi^\pm$ denote Bell
projectors. This is a mixture of "pbit-like" pieces: in the no-flip branch the
key is $\phi^\pm$ (correlated) and in the flip branch it is $\psi^\pm$
(anti-correlated), with a shield state that depends on the sign.

## 3. The partial transpose

Partial transposition on $B = B_1B_2$ acts separately on the key and shield
factors. On two qubits, write

$$
\Pi_e = |00\rangle\langle00|+|11\rangle\langle11|,\quad
\Pi_o = |01\rangle\langle01|+|10\rangle\langle10|,\quad
X_e = |00\rangle\langle11|+|11\rangle\langle00|,\quad
X_o = |01\rangle\langle10|+|10\rangle\langle01|,
$$

and $\tilde Z = |00\rangle\langle00|-|11\rangle\langle11|$. Then

$$
(\phi^\pm)^{T_B} = \tfrac12(\Pi_e \pm X_o),\qquad
(\psi^\pm)^{T_B} = \tfrac12(\Pi_o \pm X_e), \tag{4}
$$

$$
|m_0\rangle\langle m_0|^{T_B} = c^2|00\rangle\langle00| + s^2|11\rangle\langle11| + cs\,X_o,\qquad
|m_1\rangle\langle m_1|^{T_B} = s^2|00\rangle\langle00| + c^2|11\rangle\langle11| - cs\,X_o . \tag{5}
$$

Substituting into Eq. (3) and collecting terms (using $\Pi_e+\Pi_o = I$,
$c^2-s^2 = \cos2\theta$ and $2cs = \sin2\theta$):

$$
J^{T_B} =
\underbrace{\tfrac q8\,\Pi_e\otimes I \;+\; \tfrac{1-q}4\,X_e\otimes\big(\cos2\theta\,\tilde Z + \sin2\theta\,X_o\big)}_{\text{key in } K_{\rm even}=\mathrm{span}\{|00\rangle,|11\rangle\}}
\;+\;
\underbrace{\tfrac{1-q}4\,\Pi_o\otimes\Pi_e \;+\; \tfrac q8\,X_o\otimes\big(\tilde Z + X_e\big)}_{\text{key in } K_{\rm odd}=\mathrm{span}\{|01\rangle,|10\rangle\}} . \tag{6}
$$

The two parts act on orthogonal subspaces of the key, so $J^{T_B}$ is
block-diagonal.

**How to read Eq. (6).** In each key sector, the *populations* (diagonal terms)
come from one branch of the channel and the *coherences* (off-diagonal terms)
come from the other branch's twist:

- in $K_{\rm even}$, the no-flip branch supplies populations $q/8$, and the flip
  branch's shield coherence appears with weight $(1-q)/4$;
- in $K_{\rm odd}$, the flip branch supplies populations $(1-q)/4$, and the
  no-flip branch's coherence appears with weight $q/8$.

PPT requires each branch's populations to hide the other branch's coherence.

## 4. The spectrum

**$K_{\rm even}$ sector.** $X_e$ has eigenvalues $\pm1$ and commutes with
$\Pi_e$ on this sector. The shield operator $G = \cos2\theta\,\tilde Z + \sin2\theta\,X_o$
acts as $\pm\cos2\theta$ on $|00\rangle, |11\rangle$ and as $\pm\sin2\theta$ on
$(|01\rangle\pm|10\rangle)/\sqrt2$. The eight eigenvalues are therefore
$\tfrac q8 \pm \tfrac{1-q}4\cos2\theta$ and $\tfrac q8 \pm \tfrac{1-q}4\sin2\theta$,
each twice.

**$K_{\rm odd}$ sector.** Everything acts inside the shield's even subspace
$\mathrm{span}\{|00\rangle,|11\rangle\}$, where $\tilde Z + X_e$ is the matrix
$Z + X$, with eigenvalues $\pm\sqrt2$. This gives
$\tfrac{1-q}4 \pm \tfrac{\sqrt2 q}8$, each twice. On the shield's odd subspace
the sector is identically zero: four eigenvalues $0$.

Altogether:

$$
\operatorname{spec} J^{T_B} = \Big\{\tfrac q8 \pm \tfrac{1-q}4\cos2\theta,\ \ \tfrac q8 \pm \tfrac{1-q}4\sin2\theta,\ \ \tfrac{1-q}4 \pm \tfrac{\sqrt2\,q}8\ \ (\text{each twice}),\ \ 0\ (\times 4)\Big\}. \tag{7}
$$

## 5. The theorem

**Theorem 1.** For $0<q<1$, $\mathcal{N}_{q,\theta}$ is PPT if and only if
$q = 2-\sqrt2$ and $\theta \equiv \pi/8 \pmod{\pi/4}$.

*Proof.* Let $m(\theta) = \max(|\cos2\theta|, |\sin2\theta|)$. By Eq. (7),
$J^{T_B}\ge0$ if and only if

$$
\text{(i)}\ \ \tfrac q8 \ge \tfrac{1-q}4\, m(\theta)
\qquad\text{and}\qquad
\text{(ii)}\ \ \tfrac{1-q}4 \ge \tfrac{\sqrt2\,q}8 .
$$

Condition (ii) is equivalent to $q \le \tfrac{2}{2+\sqrt2} = 2-\sqrt2$.
Condition (i) is equivalent to $q \ge \tfrac{2m}{1+2m}$, which is increasing
in $m$. Since $\cos^2 2\theta + \sin^2 2\theta = 1$, we have $m(\theta) \ge 1/\sqrt2$, with
equality exactly when $|\cos2\theta| = |\sin2\theta|$, i.e. $\theta\equiv\pi/8 \pmod{\pi/4}$.
Hence (i) gives

$$
q \;\ge\; \frac{2m}{1+2m} \;\ge\; \frac{\sqrt2}{1+\sqrt2} \;=\; 2-\sqrt2 .
$$

Combining with (ii), $2-\sqrt2 \le q \le 2-\sqrt2$, so $q = 2-\sqrt2$, and
every inequality above is tight, which forces $m = 1/\sqrt2$, i.e.
$\theta\equiv\pi/8 \pmod{\pi/4}$. Conversely, at these values both (i) and (ii)
hold with equality. $\blacksquare$

## 6. Consequences

**Corollary 1 (where $q$ comes from).** The value $q = \sqrt2/(1+\sqrt2)$ in the
paper is forced: it is the only point where the no-flip populations can hide
the flip coherence (i) and the flip populations can hide the no-flip coherence
(ii) at the same time. Raising $q$ helps (i) and hurts (ii).

**Corollary 2 (the example sits on the PPT boundary).** At the paper's point,
$J^{T_B}$ has ten zero eigenvalues: four from (i) holding with equality for
both $\cos$ and $\sin$, two from (ii), and the four structural zeros. The
smallest eigenvalue is $\min\big(\tfrac q8 - \tfrac{1-q}4 m(\theta),\ \tfrac{1-q}4 - \tfrac{\sqrt2 q}8\big)$,
which is piecewise linear in $(q,\theta)$ near the point and negative in every
direction away from it. So any perturbation within the family, however small,
breaks PPT at first order (numerically: about $-4\times10^{-7}$ for a
$10^{-6}$ change in $q$).

**Corollary 3 (why the printed sign breaks PPT).** With the printed
$M_1 = \mathrm{diag}(s, c)$, the two flip-branch shield terms in Eq. (5) carry
coherence $+cs\,X_o$ each, instead of $\pm cs\,X_o$. In the correct channel
these cancel in the sum and survive only in the difference, which is paired
with the key coherence $X_e$ (that is the twist). With the printed sign the
sum keeps a term $\tfrac{1-q}4\sin2\theta\ \Pi_o\otimes X_o$, which lives on the
shield's odd subspace, a sector with **no** population at all. A Hermitian block
with zero diagonal and non-zero off-diagonal entries always has a negative
eigenvalue, here $-\tfrac{1-q}4\sin2\theta$, equal to
$\tfrac{\sqrt2}8-\tfrac14 \approx -0.0732$ at the paper's point. This is exactly
the eigenvalue we found numerically for the printed channel.

**Proposition 4 (every member is private).** For the paper's ensemble
$\rho_x = |x\rangle\langle x|\otimes \tfrac I2$:

- *Bob:* the no-flip operators give $q\,|x\rangle\langle x|\otimes\tfrac I2$ in
  total and the flip operators give $(1-q)\,|1-x\rangle\langle 1-x|\otimes\tfrac I2$
  (using $M_0^2+M_1^2 = I$), so
  $$\mathcal{N}_{q,\theta}(\rho_x) = \big(q|x\rangle\langle x| + (1-q)|1-x\rangle\langle 1-x|\big)\otimes\tfrac I2 .$$
  The shield output is maximally mixed and independent of $x$; the key arrives
  through a binary symmetric channel. Hence $I(X;B) = 1-h(q)$ exactly.
- *Environment:* $[\mathcal{N}^c(\rho_x)]_{kl} = \mathrm{Tr}(N_k\rho_xN_l^\dagger)$
  depends on $x$ only through $\langle x|a_l^\dagger a_k|x\rangle$ for key Paulis
  with $a_l^\dagger a_k \propto Z$. Each such pair's shield factor vanishes:
  $\mathrm{Tr}(P_0P_1) = \mathrm{Tr}(P_0Y) = \mathrm{Tr}(XP_1) = \mathrm{Tr}(XY) = 0$
  and $\mathrm{Tr}(M_0M_1^\dagger) = cs - sc = 0$. So the environment's state is
  the same for $x=0,1$, and $I(X;E) = 0$, for **every** $(q,\theta)$.

Therefore the private information of this ensemble is $1-h(q)$ across the whole
family, and by the Smith–Yard theorem the coherent information with a 50%
erasure channel is $\tfrac12(1-h(q))$. But only the PPT point gives
superactivation (the other members are not PPT, so nothing guarantees that
they have zero capacity on their own), so within this family the superactivation rate is exactly
$\tfrac12\big(1-h(2-\sqrt2)\big) \approx 0.0107$, and it cannot be increased by
moving $q$ or $\theta$.

## 7. What this suggests next (Step 2)

Privacy improves as $q$ moves away from $1/2$, but PPT forces $q = 2-\sqrt2 \approx 0.586$,
close to $1/2$, where $1-h(q)$ is only $0.021$. The family is too rigid: it has
no slack in either direction. Natural next questions:

1. If the weights inside each branch (the $\tfrac q2,\tfrac q2,\tfrac q4,\tfrac q4$
   split, and the shield operators) are allowed to vary, does a region open up
   where the channel is **strictly** PPT and still private?
2. If so, how large can the private information be there, and is the resulting
   superactivation more robust to noise than the paper's example?

## 8. How each claim is verified

| Claim | Symbolic check (`ppt_family_symbolic.py`) | Numerical check (`ppt_family_numeric.py`) |
|---|---|---|
| Choi decomposition, Eq. (3) | [1] exact equality | — |
| Block form, Eq. (6) | [2] exact equality | — |
| Spectrum, Eq. (7) | [3] exact, with multiplicities | [1] 500 random points, error ~1e-16 |
| Theorem 1 | [4] the bounds and where they meet | [2] grid scan and perturbations |
| Corollary 3 | [5] the eigenvalue −(1−q) sin 2θ / 4 | — |
| Proposition 4 | [6] Bob's states and environment's states exactly | [3] 200 random members |
| Figure | — | `figures/ppt_region.png` |
