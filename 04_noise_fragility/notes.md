# Step 3 · Why superactivation is so fragile under noise

## Summary

Mixing the paper's channel with depolarizing noise of weight $\delta$ keeps it
PPT, yet its private information vanishes at $\delta^*\approx0.005$. We explain
this exactly:

> **Theorem 3 (applied to the paper's channel).**
> $$P(\delta) \;=\; 0.021340 \;-\; \tfrac38\,\delta\log_2\tfrac1\delta \;-\; 1.357\,\delta \;+\; o(\delta),$$
> so the private information has **infinite negative slope** at $\delta=0$.

The coefficient $\tfrac38$ is not fitted: it is a difference of two kernel
weights, $\tfrac{10}{16}-\tfrac{2}{8}$, read off from the ranks of states the
environment can hold. The cause of the fragility is **rank deficiency**: the
environment's states use only a few of the directions available to them, and
noise fills the unused ones. It is *not* the fact that the environment learns
exactly nothing: the Step 2 optimum, which leaks a little, has the same
effective coefficient at realistic noise levels.

Every claim is checked in `fragility_analysis.py` (checks [1]–[5]).

---

## 1. Setting

For a channel $\mathcal{N}$, a noise channel $\mathcal{M}$ and $0\le\delta\le1$,
let $\mathcal{N}_\delta=(1-\delta)\mathcal{N}+\delta\mathcal{M}$, with Kraus
operators $\{\sqrt{1-\delta}K_k\}\cup\{\sqrt\delta L_l\}$. The environment holds
the full Stinespring environment of this mixture, including which branch
occurred, which is the pessimistic choice for privacy.

Two facts turn every entropy in the private information into the entropy of a
convex mixture:

- **Bob:** $\mathcal{N}_\delta(\rho)=(1-\delta)\mathcal{N}(\rho)+\delta\mathcal{M}(\rho)$.
- **Environment:** if $\psi_\rho$ purifies $\rho$ with a reference $R$, the
  global state is pure, so $H(E)=H(BR)$ with
  $$\Omega_\delta(\rho)=(1-\delta)\,\Omega_{\mathcal N}(\rho)+\delta\,\Omega_{\mathcal M}(\rho),\qquad \Omega_{\mathcal N}(\rho)=(\mathcal N\otimes\mathrm{id}_R)(\psi_\rho).$$

## 2. Lemma 1: entropy of a slightly mixed state

> **Lemma 1.** Let $\omega,\sigma$ be states and $\Pi^\perp$ the projector onto
> the kernel of $\omega$. As $\delta\to0$,
> $$H\big((1-\delta)\omega+\delta\sigma\big)=H(\omega)+\delta\log_2\tfrac1\delta\;\mathrm{Tr}\big(\Pi^\perp\sigma\big)+O(\delta).$$

*Proof sketch.* Split the space into the support $S$ of $\omega$ and its kernel
$K$. The eigenvalues near the non-zero eigenvalues of $\omega$ move by $O(\delta)$,
and since they stay away from zero, their contribution to the entropy changes by
$O(\delta)$. The remaining eigenvalues start at zero. The off-diagonal blocks
are $\delta\sigma_{SK}$, so second-order perturbation theory gives
$\delta\,\mathrm{spec}(\sigma_{KK})+O(\delta^2)$ for them. Each such eigenvalue
$\delta\mu$ contributes
$-\delta\mu\log_2(\delta\mu)=\mu\,\delta\log_2\tfrac1\delta-\delta\,\mu\log_2\mu$.
Summing over the kernel gives the coefficient $\sum\mu=\mathrm{Tr}\,\sigma_{KK}=\mathrm{Tr}(\Pi^\perp\sigma)$. $\blacksquare$

**Range of validity.** The $O(\delta)$ remainder is controlled by the smallest
*non-zero* eigenvalue $\lambda^+_{\min}$ of $\omega$, and the expansion is
accurate for $\delta\ll\lambda^+_{\min}$. If $\omega$ has eigenvalues that are
tiny but non-zero, those directions behave like kernel directions for
$\delta\gg\lambda^+_{\min}$ (see Section 6).

The source of the singularity is that $-\lambda\log\lambda$ has infinite slope
at $\lambda=0$: weight that lands in a previously unused direction costs far
more entropy than weight added to a used one.

## 3. Theorem 3: small-noise expansion of the private information

Write the **kernel weight** $k(\omega,\sigma)=\mathrm{Tr}(\Pi^\perp_\omega\sigma)$,
the weight the noise puts into directions $\omega$ does not use. For an ensemble
$\{p_x,\rho_x\}$ with average $\bar\rho$, define

$$
\kappa_E = k\big(\Omega_{\mathcal N}(\bar\rho),\Omega_{\mathcal M}(\bar\rho)\big)-\sum_x p_x\,k\big(\Omega_{\mathcal N}(\rho_x),\Omega_{\mathcal M}(\rho_x)\big),
$$

$$
\kappa_B = k\big(\mathcal N(\bar\rho),\mathcal M(\bar\rho)\big)-\sum_x p_x\,k\big(\mathcal N(\rho_x),\mathcal M(\rho_x)\big).
$$

> **Theorem 3.** As $\delta\to0$,
> $$I(X;E)_\delta=I(X;E)_0+\kappa_E\,\delta\log_2\tfrac1\delta+O(\delta),\qquad I(X;B)_\delta=I(X;B)_0+\kappa_B\,\delta\log_2\tfrac1\delta+O(\delta),$$
> and hence $P(\delta)=P(0)+(\kappa_B-\kappa_E)\,\delta\log_2\tfrac1\delta+O(\delta)$.
> In particular, if $\kappa_E>\kappa_B$, the private information has infinite
> negative slope at $\delta=0$.

*Proof.* Each Holevo quantity is $H(\text{average state})-\sum_xp_xH(\text{state for }x)$.
By Section 1, every one of these states is a mixture $(1-\delta)\omega+\delta\sigma$.
Apply Lemma 1 to each. $\blacksquare$

The theorem holds for any channel, any noise and any ensemble. The coefficients
depend only on ranks and on how the noise sits relative to kernels.

## 4. The paper's channel with depolarizing noise

Take $\mathcal{N}=\mathcal N_H$, $\mathcal M$ the completely depolarizing channel
$\mathcal D$, and the paper's ensemble $\rho_x=|x\rangle\langle x|\otimes I/2$,
with average $\bar\rho=I/4$. For the depolarizing channel,
$\Omega_{\mathcal D}(\rho)=\tfrac I4\otimes\rho_R$, where $\rho_R$ has the same
non-zero spectrum as $\rho$.

**Environment side.**
- *Average input.* $\psi_{\bar\rho}$ is maximally entangled, so
  $\Omega_{\mathcal N}(\bar\rho)$ is the Choi state, which has rank 6 out of 16
  (the six terms of Step 1, Eq. 3). And $\Omega_{\mathcal D}(\bar\rho)=I/16$. So
  $k=\tfrac{10}{16}$.
- *Each $x$.* $\rho_x$ has rank 2, so $R$ is two-dimensional and
  $\Omega_{\mathcal N}(\rho_x)$ lives in $4\times2=8$ dimensions, with rank 6.
  And $\Omega_{\mathcal D}(\rho_x)=\tfrac I4\otimes\tfrac I2=I/8$. So
  $k=\tfrac28$.

Hence $\kappa_E=\tfrac{10}{16}-\tfrac28=\tfrac38$.

**Bob's side.** By Step 1, Proposition 4,
$\mathcal N_H(\rho_x)=(q|x\rangle\langle x|+(1-q)|1-x\rangle\langle1-x|)\otimes\tfrac I2$,
which is full rank, and so is $\mathcal N_H(\bar\rho)=I/4$. All kernels are empty,
so $\kappa_B=0$.

**Result.**

| quantity | value | check |
|---|---|---|
| $\kappa_E$ | $3/8$ | measured slope 0.374992 |
| $\kappa_B$ | $0$ | — |
| slope of $P$ | $-3/8$ | measured −0.374993 |
| linear coefficient $b$ | −1.357 (fitted) | — |
| $P(0)$ | 0.021340 | Step 0 |
| zero of $P$, $\delta^*$ | **0.005062** | root-finding |
| superactivation rate | $\tfrac12P(\delta)$ | Smith–Yard theorem |

The decade-by-decade slope is 0.375 everywhere from $\delta=10^{-2}$ down to
$10^{-10}$. For this channel the asymptotic regime starts immediately, because
the smallest non-zero eigenvalue involved is large (0.146).

## 5. Why this makes superactivation fragile

The environment's states in the noiseless channel use only a few directions:
6 of 16 for the average input, 6 of 8 for each key value. Noise hands the
environment weight in the unused directions, and by Lemma 1 each unit of weight
there is worth about $\log_2(1/\delta)$ bits of entropy.

The average state has proportionally far more unused directions ($10/16$) than
each conditional state ($2/8$). So the noise raises $H(\bar E)$ much faster than
$H(E_x)$, which is exactly an increase in the environment's information about
$x$. Bob's states are already full rank, so for him the noise is a smooth $O(\delta)$
effect. The net result: private information is lost at rate $\log_2(1/\delta)$
per unit of noise, which is infinite at $\delta=0$.

A design principle follows from Theorem 3: **a private channel is robust in this
sense only if $\kappa_E\le\kappa_B$**. For example, if the environment-side
states for the average input are full rank, the first term of $\kappa_E$
vanishes and $\kappa_E\le0$. Whether full rank on the environment side is
compatible with PPT and privacy is a natural question for Step 4.

## 6. The Step 2 optimum: zero leakage is not the cause

In Step 2 we suggested the steep loss might come from $I(X;E)$ starting at
exactly zero, which the Step 2 optimum avoids. **That suggestion was wrong.**
For the optimum (the raw optimiser solution at margin 0, 8 Kraus operators):

- the environment-side states have rank 8/16 (average) and 8/8 (each $x$), so
  asymptotically $\kappa_E=\tfrac{8}{16}-0=\tfrac12$, *larger* than the
  paper's. The measured slope reaches 0.4998 between $10^{-8}$ and $10^{-9}$ and
  0.5000 below that;
- but some of those eigenvalues are tiny: two in the average state (about
  $2.8\times10^{-7}$ and $3.1\times10^{-7}$) and two in each conditional state
  (about $2.3\times10^{-7}$ and $3.6\times10^{-7}$). For $\delta$ well above that scale they act as kernel directions, and
  counting them as such gives effective ranks 6/16 and 6/8, exactly the paper's,
  and an effective coefficient of exactly $\tfrac38$.

| decade of δ | 1e-2..1e-3 | 1e-3..1e-4 | 1e-4..1e-5 | 1e-5..1e-6 | 1e-6..1e-7 | 1e-7..1e-8 | 1e-8..1e-9 | 1e-9..1e-10 |
|---|---|---|---|---|---|---|---|---|
| slope of I(X;E), optimum | 0.376 | 0.377 | 0.388 | 0.437 | 0.486 | 0.498 | 0.500 | 0.500 |
| slope of I(X;E), paper | 0.376 | 0.375 | 0.375 | 0.375 | 0.375 | 0.375 | 0.375 | 0.375 |

So at realistic noise levels both channels are equally fragile. The optimum
survives more noise ($\delta^*=0.0064$ against $0.0051$) only because it starts
higher (0.0259 against 0.0213) and has a better linear term. The optimiser
apparently drifted to the same effective rank structure as the paper's channel.

## 7. What this suggests next (Step 4)

Theorem 3 makes the next questions concrete, because $\kappa_E$ and $\kappa_B$
can be computed for any noise model in seconds:

1. **Other noise models.** Dephasing or amplitude damping, acting before or
   after the channel, on the key or on the shield. Which give $\kappa_E>\kappa_B$
   (fragile) and which do not?
2. **Robust channels.** Are there PPT private channels whose environment-side
   states are full rank, so that $\kappa_E\le\kappa_B$ for every noise model?
   And what does that cost in privacy (compare Step 2's frontier)?

## 8. How each claim is verified

| Claim | Check in `fragility_analysis.py` |
|---|---|
| Lemma 1 | [1] five random rank-deficient states, coefficient agrees to ~1e-5 |
| Ranks and kernel weights; $\kappa_E=3/8$, $\kappa_B=0$ for the paper's channel | [2] |
| Measured slopes match Theorem 3 | [2], [3] (fit over δ = 1e-9, 1e-10) |
| $\delta^*=0.005062$ (paper), $0.006360$ (optimum) | [4] |
| Decade table; tiny eigenvalues of the optimum; effective ranks and effective $\kappa_E=3/8$ | [5] |
| Figure | `figures/fragility.png` |
