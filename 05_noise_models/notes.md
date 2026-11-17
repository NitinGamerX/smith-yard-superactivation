# Step 4 · Other noise models, and whether robustness can be bought

## Summary

1. **Theorem 3 extends to physical noise.** For any noise family that depends
   smoothly on its strength $g$ (depolarizing, dephasing, amplitude damping,
   before or after the channel), the private information obeys
   $P(g)=P(0)+(\kappa_B-\kappa_E)\,g\log_2\tfrac1g+O(g)$, with generalised
   kernel weights. Predicted and measured coefficients agree to four decimals for
   all 38 cases (19 models × 2 channels).
2. **Every noise model is fragile.** In all 38 cases $\kappa_E>0$ and $\kappa_B=0$,
   so the private information always has infinite initial slope.
3. **Dephasing is worst, amplitude damping mildest.** For the paper's channel, the
   coefficient is exactly 1 for dephasing on the key (privacy gone at $g^*=0.0021$)
   and $\sqrt2/8\approx0.177$ for amplitude damping on the key ($g^*\approx0.011$).
   Coefficients for "both qubits" are the sum of key and shield.
4. **Robustness costs privacy.** A full-rank Choi state removes the singular loss
   for every noise model, but privacy survives only if its smallest eigenvalue is
   below about $4\times10^{-4}$. Designing such channels beats simply adding noise
   only marginally, and the protection applies only to noise well below that
   eigenvalue.

---

## 1. Generalised Lemma 1

> **Lemma 1′.** If $\Omega_g=\omega+g\Delta+O(g^2)$ is a family of states, then
> $$H(\Omega_g)=H(\omega)+g\log_2\tfrac1g\;\mathrm{Tr}\big(\Pi^\perp_\omega\Delta\big)+O(g),$$
> and the **kernel weight** is $\mathrm{Tr}(\Pi^\perp_\omega\Delta)=\lim_{g\to0}\mathrm{Tr}(\Pi^\perp_\omega\Omega_g)/g\ \ge0$.

The proof is the same as Lemma 1 (Step 3): the kernel block of $\Omega_g$ is
$g\,\Pi^\perp\Delta\Pi^\perp+O(g^2)$ and is positive semidefinite, while the
support eigenvalues move by $O(g)$. Lemma 1 is the case $\Delta=\sigma-\omega$.

**Remark (only jumps matter).** If the noise acts as
$\rho\mapsto\rho+g\big[\sum_jL_j\rho L_j^\dagger-\tfrac12\{\sum_jL_j^\dagger L_j,\rho\}\big]+O(g^2)$,
the anticommutator term has no kernel block (because $\omega\Pi^\perp=0$), so only
the jump terms $L_j\omega L_j^\dagger$ contribute: only noise events that move
weight into directions $\omega$ does not use cost entropy at rate $\log(1/g)$.

Applying Lemma 1′ to every term of the two Holevo quantities, exactly as in
Theorem 3, gives the expansion in the summary. In the code
(`noise_models.coefficients`), kernel weights are read off as
$\mathrm{Tr}(\Pi^\perp\Omega_g)/g$ at $g=10^{-9}$, and every coefficient is
checked against the measured slope at $g=10^{-9},10^{-10}$.

## 2. The noise survey

Noise acts on the key qubit, the shield qubit, or both, **before** the channel
($\mathcal N\circ\mathcal E_g$) or **after** it ($\mathcal E_g\circ\mathcal N$).
The environment holds the records of both the noise and the channel.

**Paper's channel** ($P(0)=0.021340$):

| noise model | κ_E (κ_B = 0) | privacy gone at g* | P at g = 10⁻³ |
|---|---|---|---|
| global depolarizing mixture (Step 3) | 0.3750 | 0.00506 | 0.01625 |
| depolarizing, key | 0.4268 = (2+√2)/8 | 0.00463 | 0.01579 |
| depolarizing, shield | 0.2714 | 0.00740 | 0.01767 |
| depolarizing, both | 0.6982 | 0.00280 | 0.01268 |
| dephasing, key | **1.0000** | **0.00206** | 0.00993 |
| dephasing, shield | 0.5000 | 0.00441 | 0.01543 |
| dephasing, both | 1.5000 | 0.00138 | 0.00519 |
| amplitude damping, key | 0.1768 = √2/8 | 0.0110 | 0.01879 |
| amplitude damping, shield | 0.1464 = (2−√2)/4 | 0.0157 | 0.01940 |
| amplitude damping, both | 0.3232 | 0.0060 | 0.01695 |

For the paper's channel, noise before and after the channel gives the same
coefficients (and the same $g^*$ up to the last digit for amplitude damping). The
full table for both channels, both sides and the measured slopes is in
`results/survey_table.md`.

**Observations.**

- **Always fragile.** $\kappa_B=0$ in every case, because Bob's states are full
  rank before any noise (Step 1, Proposition 4); noise cannot give Bob a
  $g\log(1/g)$ gain. And $\kappa_E>0$ in every case.
- **Noise that measures the key is worst.** Dephasing on the key acts like a weak
  Z-basis measurement whose record goes to the environment, which is exactly the
  basis the key lives in; its coefficient is 1. Amplitude damping only leaks
  information when a decay actually happens.
- **Additivity.** "Both" equals key plus shield for every noise type (for example
  $1+0.5=1.5$), since at first order a jump happens on one qubit or the other.
- **The Step 2 optimum** is equally fragile under every model (coefficients
  0.25–1.56), and survives slightly more noise only because it starts higher.

![survey](figures/survey.png)

## 3. Can robustness be bought?

By Theorem 3, the singular loss comes from the kernel of the environment's state
for the average input. For the paper's ensemble that state is the Choi state $J$.
If $J$ is **full rank**, its kernel is empty and $\kappa_E\le0$ for every noise
model at once.

We searched the key/shield family with four shield operators per key Pauli
(16 Kraus operators, enough for rank 16), maximising private information subject
to PPT and $\lambda_{\min}(J)\ge\mu$. The search starts from the **baseline**
(the Step 2 optimum mixed with just enough depolarizing noise to reach the same
$\mu$), so it can only improve on it.

| μ = λ_min(J) | designed channel | baseline |
|---|---|---|
| 1 × 10⁻⁴ | 0.01846 | 0.01822 |
| 2 × 10⁻⁴ | 0.01170 | 0.01170 |
| 3 × 10⁻⁴ | 0.00643 | 0.00563 |
| 4 × 10⁻⁴ | 0.00092 | −0.00014 |
| 1 × 10⁻³ | negative | negative |

For the designed channel at $\mu=3\times10^{-4}$ (`robust_check.py`):

- its asymptotic $\kappa_E$ is 0 for all 19 noise models: no singular loss as $g\to0$;
- but the protection fades once $g$ approaches $\mu$: the effective coefficient
  is 0.000 for $g\lesssim10^{-5}$, 0.021 at $g\approx6\times10^{-4}$, 0.057 at
  $2\times10^{-3}$ and 0.128 at $6\times10^{-3}$ (paper's channel: 0.375 throughout).

![robust](figures/robust.png)

**Conclusion.** Within this family, robustness against the singular loss is
available only at a steep price: privacy requires $\mu\lesssim4\times10^{-4}$,
and designing for full rank gains at most a little over simply adding noise. A
private PPT channel here can be made robust only against noise far weaker than
the noise it already contains.

## 4. Caveats

- The family is restricted (key Pauli ⊗ shield operator, one key and one shield qubit).
- The searches are local and start from the baseline; better designs may exist.
- The paper's ensemble is used throughout; other ensembles change the coefficients.
- The closed forms in the table ((2+√2)/8, √2/8, (2−√2)/4) were recognised from
  the numerics, not derived; deriving them is a possible extension.

## 5. How each claim is verified

| Claim | Where |
|---|---|
| Lemma 1′ coefficients match measured slopes (38 cases) | `noise_survey.py` (columns "pred." and "meas.") |
| Survey table, g*, P at 10⁻³ | `noise_survey.py` → `results/survey_table.md`, `results/survey.json` |
| Robust search table | `robust_search.py` → `results/robust_*.json` |
| κ_E = 0 for the designed channel; effective coefficients | `robust_check.py` |
| Figures | `figures/survey.png`, `figures/robust.png` |
