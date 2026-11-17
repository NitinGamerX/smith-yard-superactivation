# 03 · Step 2: beyond the family — how much slack can a private PPT channel have?

**Question.** Step 1 showed the paper's channel has zero *PPT margin*: it sits
exactly on the boundary of the PPT set. Can a private PPT channel have a
positive margin (so that its zero quantum capacity is robust), and what does
that cost in privacy?

**Answers** (details and proofs in [`notes.md`](notes.md)):

1. **Theorem 2.** For any channel whose Choi state has a Bell-diagonal key, PPT
   reduces to four 4×4 conditions: each branch's shield populations must
   dominate the other branch's shield coherence. (Theorem 1 of Step 1 is a
   special case.)
2. **A better example.** Searching channels of the form (key Pauli) ⊗ (any
   shield operator), we found a PPT channel with private information
   **0.02590** (paper: 0.02134), i.e. superactivation rate **0.01295** (paper:
   0.01067), confirmed by a direct computation with the erasure channel.
3. **Much more slack.** Privacy survives up to a PPT margin of about
   1.21 × 10⁻³, **3.7×** further than the paper's channel with added
   depolarizing noise (3.25 × 10⁻⁴).
4. **Zero leakage is not optimal.** The optimum lets the environment learn a
   little (I(X;E) ≈ 0.003) and gains more on Bob's side.

![frontier](figures/frontier.png)

All reported numbers are **certified**: each optimiser output is mixed with the
smallest amount of depolarizing noise that makes its PPT margin provably ≥ η,
and every quantity is computed on that repaired channel.

## Files

| File | What it is |
|---|---|
| [`notes.md`](notes.md) | Theorem 2 and proof, the frontier, findings, caveats |
| `keyshield.py` | The channel family, the paper's channel as a member, and the certification step (imported by the scripts below) |
| `frontier_search.py` | Constrained search for each margin η; saves certified channels and `results/frontier.json` |
| `verify_best.py` | Independent check of the best channels (completeness, Theorem 2, PPT margin, private information, direct superactivation with the erasure channel, coherent information alone) |
| `make_figures.py` | Makes `figures/frontier.png`, including the paper-plus-noise reference line |
| `results/frontier.json`, `results/frontier_table.txt` | The frontier (margin, private information, rate, certified margin, repair weight) |
| `results/best_kraus_eta*.npy` | Certified optimal channels, as arrays of Kraus operators (shape: n × 4 × 4) |
| `results/best_vector_eta*.npy` | Raw optimiser solutions (used to warm-start the next margin) |
| `results/verify_best_output.txt`, `results/make_figures_output.txt` | Reference outputs |

## How to run

From this folder:

```bash
python verify_best.py        # ~1 minute: checks the saved channels
python make_figures.py       # ~10 seconds: regenerates the figure
python frontier_search.py    # ~11 minutes: reruns the whole search (overwrites results/)
python frontier_search.py 1e-3 1.1e-3   # rerun only some margins
```

The saved results let you check and plot everything **without** rerunning the
search. A rerun should reproduce the table to about four decimal places;
SLSQP's path can differ slightly across NumPy/SciPy versions.

## Notes on the search

- Family: R = 2 shield operators per key Pauli, so up to 8 Kraus operators
  (the paper's channel uses 6). The parametrisation (`kraus_from_vector`)
  guarantees a valid channel for every parameter vector, via a polar decomposition.
- Objective: private information of the paper's ensemble ρ_x = |x⟩⟨x| ⊗ I/2.
- Constraint: all eigenvalues of the partially transposed Choi matrix ≥ η.
- These are local optima, so the frontier is a **lower bound** on what the family can achieve.
