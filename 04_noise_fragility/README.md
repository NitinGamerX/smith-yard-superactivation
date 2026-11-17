# 04 · Step 3: why superactivation is so fragile under noise

**Question.** Mixing the paper's channel with a little depolarizing noise keeps
it PPT, yet its private information vanishes at δ ≈ 0.5%. Why so fast? Is the
growth of the environment's information really δ log(1/δ)?

**Answer** (proofs in [`notes.md`](notes.md)): yes, and the coefficient is exact.

> **Theorem 3.** For any channel N, noise M and ensemble, mixing with weight δ gives
> P(δ) = P(0) + (κ_B − κ_E) δ log₂(1/δ) + O(δ),
> where κ_E and κ_B are differences of *kernel weights*: how much of the noise
> lands in directions the environment's (resp. Bob's) states do not use.

For the paper's channel with depolarizing noise, κ_E = 10/16 − 2/8 = **3/8** and
κ_B = 0, so

  P(δ) = 0.021340 − (3/8) δ log₂(1/δ) − 1.357 δ + o(δ),

which has **infinite negative slope** at δ = 0 and reaches zero at δ* = 0.005062.
The measured slope matches 3/8 to five digits.

**The cause is rank deficiency, not zero leakage.** The environment's states use
only 6 of the 16 (average input) or 6 of the 8 (each key value) available
directions, while Bob's states are full rank. The Step 2 optimum, which leaks a
little to the environment, has the *same* effective coefficient 3/8 at realistic
noise levels. (This corrects a suggestion made at the end of Step 2.)

![fragility](figures/fragility.png)

## Files

| File | What it is |
|---|---|
| [`notes.md`](notes.md) | Lemma 1, Theorem 3, the paper's channel worked out by hand, interpretation, the Step 2 optimum |
| `expansion.py` | The general tools: output–reference joint states, kernel weights, κ_E and κ_B for any channel, noise and ensemble |
| `fragility_analysis.py` | Checks [1]–[5]: Lemma 1 on random states, κ's and measured slopes for both channels, δ*, decade-by-decade slopes, effective ranks; makes the figure |
| `results/fragility_output.txt` | Reference output |
| `results/fragility_results.json` | All numbers (κ's, slopes, δ*, ranks, decade table) |
| `results/sweep.csv` | Private information vs δ for both channels (the figure's data) |
| `figures/fragility.png` | (a) [P(δ) − P(0)]/δ against log₂(1/δ): straight lines with slope κ_B − κ_E; (b) P(δ) and the zero crossing |

## How to run

From this folder:

```bash
python fragility_analysis.py     # about 5 seconds
```

It uses `../common/qtools.py` and the saved Step 2 optimum in
`../03_beyond_the_family/results/`.

## Conventions

- The noisy channel is (1 − δ)N + δM with Kraus operators {√(1−δ) K_k} ∪ {√δ L_l};
  the environment holds the full environment of this mixture, including which
  branch occurred.
- Logarithms are base 2, so the coefficients multiply δ log₂(1/δ).
- "Rank" counts eigenvalues above 1e-10 (exact ranks); "effective rank" counts
  eigenvalues above 1e-5 (Section 6 of the notes).
