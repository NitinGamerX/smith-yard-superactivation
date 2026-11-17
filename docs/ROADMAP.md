# Roadmap

The follow-up work promised in Section 6 of the intermediate report, broken
into steps. Each step gets its own folder with code and a README. Steps may be
reordered or replaced if something more interesting comes up.

Status legend: ✅ done · 🔄 in progress · ⬜ not started

| Step | Folder | Question | Status |
|---|---|---|---|
| 0 | `01_reproduction/` | Set up the repository; reproduce every number in the paper | ✅ |
| 1 | `02_ppt_structure/` | **Why is the example PPT?** Closed-form spectrum of the partial transpose for the family N_{q,θ}; is the paper's channel an isolated PPT point, and where does q = 2 − √2 come from? | ✅ Theorem 1: PPT iff (q, θ) = (2 − √2, π/8 mod π/4) |
| 2 | `03_beyond_the_family/` | **Is there slack anywhere?** In larger families of key/shield channels, is there a region that is strictly PPT and still has positive private information? | ✅ Theorem 2 (PPT test for Bell-diagonal keys); certified frontier: privacy up to margin 1.2 × 10⁻³ (3.7× the noisy paper channel); a PPT channel with rate 0.01295 > 0.01067 |
| 3 | `04_noise_fragility/` | **Why is superactivation so fragile?** Small-δ asymptotics of I(X;B) and I(X;E) under depolarizing noise; is the growth of I(X;E) really δ log(1/δ)? | ✅ Theorem 3: P(δ) = P(0) + (κ_B − κ_E) δ log₂(1/δ) + O(δ); for the paper's channel κ_E = 3/8, κ_B = 0; cause is rank deficiency, not zero leakage |
| 4 | `05_noise_models/` | **Other noise and other inputs.** Noise before/after the channel (depolarizing, dephasing, amplitude damping) on key vs shield; can robustness be bought? | ✅ Lemma 1′; all 19 noise models fragile (dephasing worst, κ = 1; amplitude damping mildest); full-rank designs remove fragility only for noise ≪ μ ≲ 4 × 10⁻⁴ |
| 5 | `06_thresholds/` | **Sharper thresholds.** Optimise inputs to widen the non-convexity range (p < 0.044) and the erasure window (ε < 0.5054) | ✅ Inputs cannot improve either window (paper's input appears optimal); the Step 2 optimum widens them to p < 0.0643 and ε < 0.5066 |
| 6 | `07_recent_channels/` | (next) **Stretch:** connections with recently proposed zero-capacity channels | ⬜ |
| 7 | `report/` | Final report | ⬜ |

## Working rules

- Every number that goes into a report must be produced by a script in this repository.
- Each folder's README says what each script computes and which report section uses it.
- Analytical results are written up in the step's folder (`notes.md`) and checked numerically.
