# Step 2 · Beyond the family: how much slack can a private PPT channel have?

## Summary

Step 1 showed that the paper's channel is an isolated PPT point of its family:
it has zero **PPT margin** (smallest eigenvalue of the partially transposed
Choi matrix), so arbitrarily small changes can break PPT. Here we ask how much
margin a private PPT channel can have, and at what cost in privacy.

1. **Theorem 2** generalises Step 1's block argument to every channel whose
   Choi state has a Bell-diagonal key: the PPT test reduces to four $4\times4$
   conditions, "each branch's shield populations must dominate the other
   branch's shield coherence".
2. **The privacy–margin frontier.** Searching the family of channels
   $\{a\otimes b\}$ (key Pauli ⊗ arbitrary shield operator), with every result
   certified, we find:
   - at margin $\eta=0$, a channel with private information **0.02590**
     (paper: 0.02134), i.e. superactivation rate **0.01295** (paper: 0.01067),
     confirmed by a direct computation with the erasure channel;
   - privacy survives up to margin $\eta\approx1.21\times10^{-3}$, **3.7×**
     further than the paper's channel with depolarizing noise
     ($3.25\times10^{-4}$).
3. **Zero leakage is not optimal.** The paper's channel achieves $I(X;E)=0$.
   The optimum lets the environment learn a little ($I(X;E)\approx0.003$) and
   in exchange gives Bob key information carried jointly by the key and shield.

---

## 1. The family

Let the key Paulis be $a\in\{I,Z,X,Y\}$ ($I,Z$ keep the key bit, $X,Y$ flip it)
and consider channels with Kraus operators

$$
a\otimes b_{a,j},\qquad j=1,\dots,R,\qquad \sum_{a,j} b_{a,j}^\dagger b_{a,j}=I, \tag{1}
$$

with arbitrary $2\times2$ shield operators $b_{a,j}$ (we use $R=2$). The paper's
channel is the member with $b_{I,\cdot}=\{\sqrt{q/2}P_0,\sqrt{q/4}X\}$,
$b_{Z,\cdot}=\{\sqrt{q/2}P_1,\sqrt{q/4}Y\}$, $b_{X,\cdot}=\{\sqrt{1-q}M_0\}$,
$b_{Y,\cdot}=\{\sqrt{1-q}M_1\}$.

As in Step 1 (Eq. 2 there), each Kraus operator contributes a Bell vector on
the key pair $(R_1,B_1)$ times a vector on the shield pair $(R_2,B_2)$, with the
Bell vector fixed by $a$: $I\to\phi^+$, $Z\to\phi^-$, $X\to\psi^+$, $Y\to\psi^-$.
So the Choi state has a **Bell-diagonal key**:

$$
J=\sum_{\beta\in\{\phi^\pm,\psi^\pm\}} \beta\otimes S_\beta,\qquad S_\beta\ge0\ \text{ (unnormalised shield operators)}. \tag{2}
$$

## 2. Theorem 2: the PPT test for a Bell-diagonal key

Define, for each branch, the shield **population** and **coherence**

$$
A_\phi=S_{\phi^+}+S_{\phi^-},\quad D_\phi=S_{\phi^+}-S_{\phi^-},\qquad
A_\psi=S_{\psi^+}+S_{\psi^-},\quad D_\psi=S_{\psi^+}-S_{\psi^-},
$$

and write $^{\Gamma}$ for the partial transpose on the shield output $B_2$.

> **Theorem 2.** For $J$ of the form (2),
> $$\operatorname{spec}J^{T_B}=\tfrac12\operatorname{spec}\big(A_\phi^\Gamma+D_\psi^\Gamma\big)\cup\tfrac12\operatorname{spec}\big(A_\phi^\Gamma-D_\psi^\Gamma\big)\cup\tfrac12\operatorname{spec}\big(A_\psi^\Gamma+D_\phi^\Gamma\big)\cup\tfrac12\operatorname{spec}\big(A_\psi^\Gamma-D_\phi^\Gamma\big).$$
> In particular, $J$ is PPT if and only if
> $$A_\phi^\Gamma\pm D_\psi^\Gamma\ge0\qquad\text{and}\qquad A_\psi^\Gamma\pm D_\phi^\Gamma\ge0 .$$

*Proof.* Using Step 1's Eq. (4), $(\phi^\pm)^{T_B}=\tfrac12(\Pi_e\pm X_o)$ and
$(\psi^\pm)^{T_B}=\tfrac12(\Pi_o\pm X_e)$ on the key, so

$$
J^{T_B}=\tfrac12\Big(\Pi_e\otimes A_\phi^\Gamma+X_e\otimes D_\psi^\Gamma\Big)+\tfrac12\Big(\Pi_o\otimes A_\psi^\Gamma+X_o\otimes D_\phi^\Gamma\Big).
$$

The first bracket acts on the key sector $K_{\rm even}=\mathrm{span}\{|00\rangle,|11\rangle\}$,
where $\Pi_e$ is the identity and $X_e$ is a Pauli $X$ with eigenvectors
$\phi^\pm$ and eigenvalues $\pm1$. So on $K_{\rm even}$ the operator equals
$\tfrac12\big[\phi^+\otimes(A_\phi^\Gamma+D_\psi^\Gamma)+\phi^-\otimes(A_\phi^\Gamma-D_\psi^\Gamma)\big]$.
Likewise on $K_{\rm odd}$ it equals
$\tfrac12\big[\psi^+\otimes(A_\psi^\Gamma+D_\phi^\Gamma)+\psi^-\otimes(A_\psi^\Gamma-D_\phi^\Gamma)\big]$.
These four pieces act on orthogonal subspaces, which gives the spectrum. $\blacksquare$

**Reading.** The no-flip branch ($\phi^\pm$) supplies the population $A_\phi$ that
must hide the flip branch's coherence $D_\psi$, and the flip branch supplies
$A_\psi$ to hide $D_\phi$. The difference $D$ between the two shield states of a
branch is exactly the key-dependent twist that makes the key secret. So PPT asks
each branch to pay for the other branch's twist.

Applied to the paper's channel, Theorem 2 reproduces Step 1's spectrum (Eq. 7
there); `verify_best.py` check [2] confirms the formula to $10^{-16}$ for the
paper's channel and for both optimised channels below.

## 3. The privacy–margin frontier

**PPT margin.** $\eta=\lambda_{\min}(J^{T_B})$. A channel with margin $\eta>0$
stays PPT under any perturbation that changes $J^{T_B}$ by less than $\eta$ in
operator norm, so the margin measures how robust its zero quantum capacity is.

**Search.** For each $\eta$ we maximised the private information
$I(X;B)-I(X;E)$ for the paper's ensemble $\rho_x=|x\rangle\langle x|\otimes I/2$
over the family (1), subject to $\lambda_{\min}(J^{T_B})\ge\eta$ (SLSQP, warm
started from the previous margin and from a perturbed paper channel).

**Certification.** The optimiser satisfies the constraint only up to about
$10^{-6}$. Each optimum is therefore mixed with the completely depolarizing
channel, whose Choi state is $I/16$, with the smallest weight $d$ that makes
$(1-d)\lambda_{\min}+d/16\ge\eta$ hold exactly. All numbers below are for these
repaired channels ($d\le2\times10^{-5}$ in every case).

| margin η | private information | superactivation rate |
|---|---|---|
| 0 | **0.025896** | **0.012948** |
| 1×10⁻⁴ | 0.022710 | 0.011355 |
| 2×10⁻⁴ | 0.020212 | 0.010106 |
| 4×10⁻⁴ | 0.015612 | 0.007806 |
| 6×10⁻⁴ | 0.011402 | 0.005701 |
| 8×10⁻⁴ | 0.007468 | 0.003734 |
| 1.0×10⁻³ | 0.003760 | 0.001880 |
| 1.1×10⁻³ | 0.001970 | 0.000985 |
| 1.2×10⁻³ | 0.000189 | 0.000094 |
| 1.3×10⁻³ | negative | — |

The superactivation rate is half the private information by the Smith–Yard
theorem (a four-dimensional 50% erasure channel suffices, since both ensemble
states have rank 2). For the $\eta=0$ and $\eta=10^{-3}$ channels we also
computed the coherent information with the erasure channel **directly** from
both Stinespring isometries (`verify_best.py`, check [4]); it agrees with half
the private information to all printed digits.

![frontier](figures/frontier.png)

## 4. Findings

**Finding 1: a better four-dimensional example.** At $\eta=0$ the search finds a
PPT channel in the family with private information 0.02590, 21% above the
paper's 0.02134, giving superactivation rate 0.01295 with the same
four-dimensional erasure channel. Like the paper's channel, it sits on the PPT
boundary (margin $\approx10^{-16}$).

**Finding 2: much more slack is possible.** Adding depolarizing noise to the
paper's channel buys margin at a steep cost, and privacy is gone at
$\eta\approx3.25\times10^{-4}$. Optimising the whole channel keeps privacy up to
$\eta\approx1.21\times10^{-3}$, about 3.7 times further, and the frontier falls
almost linearly in $\eta$.

**Finding 3: the optimum gives up zero leakage.** Compared with the paper's
channel, the $\eta=0$ optimum has

| | paper | optimum (η = 0) |
|---|---|---|
| key flip probability | 0.4142 | 0.4355 |
| I(X;B) | 0.02134 | 0.02883 |
| I(X;E) | 0 | 0.00294 |

Its key is *noisier*: measuring the key qubit alone would give Bob only
$1-h(0.4355)=0.0120$. Yet his full output carries 0.0288, so the rest must come
from the shield and its correlations with the key qubit. In the paper's channel
the shield output is maximally mixed and independent of everything (Step 1,
Proposition 4). The
environment learns a little, but Bob gains more. The paper's design principle,
"the environment learns nothing", is therefore not optimal even within its own
broader family.

**Connection to Step 3.** The paper's line in panel (a) drops steeply as soon as
noise is added, while the optimised frontier is nearly linear. We suggested here
that the steepness might come from $I(X;E)$ starting at exactly zero. **Step 3
showed this is not the cause**: the steepness is a $\delta\log(1/\delta)$ effect
of rank deficiency, and the optimum is just as fragile at realistic noise levels
(see `04_noise_fragility/notes.md`, Section 6). The frontier here is nearly
linear because it re-optimises the channel at each margin, rather than adding
noise to one fixed channel.

## 5. Caveats

- **Lower bounds, not maxima.** The search is local (two starts per margin), so
  the frontier is a lower bound on what the family can achieve.
- **Restricted family.** Two shield operators per key Pauli ($R=2$), one key
  qubit and one shield qubit. Larger $R$ or larger shields could do better.
- **Fixed ensemble.** We used the paper's ensemble throughout. Optimising the
  ensemble as well can only increase the private information.
- **Rigour of the margin.** The certified margins are exact up to
  floating-point error (about $10^{-16}$).
- **Novelty.** We have not yet checked whether better four-dimensional PPT
  private channels are already known (for example in the work of Horodecki et
  al. on low-dimensional PPT key states). The safe claim is "better than the
  paper's example".

## 6. How each claim is verified

| Claim | Where |
|---|---|
| Theorem 2 | proof above; `verify_best.py` check [2] (three channels, error ~1e-16) |
| Frontier values | `frontier_search.py` → `results/frontier.json` |
| Certified margins | `frontier_search.py` (repair step); `verify_best.py` check [2] recomputes them |
| Superactivation rate of the optima | `verify_best.py` check [4], direct computation with the erasure channel |
| Channels alone have zero coherent information | `verify_best.py` check [5] |
| 3.7× more slack; figure | `make_figures.py` |
