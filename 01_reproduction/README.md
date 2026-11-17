# 01 · Reproduction of the paper's numbers

`superactivation_numerics.py` builds the paper's four-dimensional Horodecki
channel N_H from its six Kraus operators and checks every quantitative claim of
the supporting material, plus the extra quantities reported in our
intermediate report.

## How to run

```bash
python superactivation_numerics.py
```

Runtime is about 15 seconds (check 9, a local optimisation, takes most of it).
Compare the output with [`expected_output.txt`](expected_output.txt).

## What each check does

| Check | What it computes | Where it is used in the report |
|---|---|---|
| 1 | Kraus completeness, Σ K†K = I | Sec. 4.1 |
| 2 | Choi matrix: positivity, partial transpose, rank; printed vs corrected M₁ | Table 2 |
| 3 | I(X;B), I(X;E) for the ensemble ρ_x = \|x⟩⟨x\| ⊗ I/2; the 1 − h(q) bound | Table 2, Sec. 4.2 |
| 4 | Max coherent information of N_H alone over 20 000 random inputs (should be 0) | Sec. 4 |
| 5 | I_c(N_H ⊗ A_e, ρ^AC), two independent ways | Table 2 |
| 6 | Sweep of the erasure probability ε | Sec. 4.2 |
| 7 | Purification without disjoint supports | Sec. 3.2 |
| 8 | Paper's non-convexity threshold p < I/(c + I) | Table 2 |
| 9 | Local search for better inputs ρ^AC | Sec. 4 |
| 10 | Exact two-copy term I_c(N_H ⊗ N_H, ρ^AC) and the improved threshold | Sec. 4.2 |
| 11 | PPT test when perturbing (q, θ) | Sec. 6 |
| 12 | Depolarizing-noise sweep | Table 3 |

## Conventions

- Logarithms are base 2; entropies are von Neumann entropies in bits.
- Two-qubit input A = A₁A₂ with A₁ the "key" and A₂ the "shield"; `np.kron(a, b)` acts as a on A₁ and b on A₂.
- `M1` is the **sign-corrected** matrix ½ diag(√(2−√2), −√(2+√2)).
  `M1_PRINTED` is the version printed in the paper, used only in check 2 to show it is not PPT.
- The complementary channel (what the eavesdropper sees) is computed from the
  Kraus operators as [N^c(ρ)]_kl = Tr(K_k ρ K_l†).
- The 50% erasure channel on a d-dimensional input C outputs a (d+1)-dimensional
  system, with index d as the erasure flag.
