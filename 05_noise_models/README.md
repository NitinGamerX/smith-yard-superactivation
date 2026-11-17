# 05 · Step 4: other noise models, and whether robustness can be bought

**Questions.** Is superactivation fragile under every kind of noise, or only
depolarizing? Can a PPT private channel be designed to avoid the fragility?

**Answers** (details in [`notes.md`](notes.md)):

1. Step 3's theorem extends to any smooth noise family (Lemma 1′); predictions
   match measured slopes to four decimals in all 38 cases tested.
2. **Every one of 19 noise models is fragile** (infinite initial slope) for both
   the paper's channel and the Step 2 optimum.
3. **Dephasing the key is worst** (coefficient exactly 1, privacy gone at
   g* ≈ 0.002); **amplitude damping is mildest** (√2/8 ≈ 0.18, g* ≈ 0.011–0.016).
4. A full-rank Choi state removes the fragility for all noise models, but privacy
   survives only if its smallest eigenvalue is ≲ 4 × 10⁻⁴, and designed channels
   barely beat adding noise.

![survey](figures/survey.png)

## Files

| File | What it is |
|---|---|
| [`notes.md`](notes.md) | Lemma 1′, the survey, the robustness search, conclusions |
| `noise_models.py` | Single-qubit noise families, lifting to key/shield, composition before/after the channel, generalised κ's |
| `noise_survey_models.py` | The list of 19 noise models (shared by the scripts) |
| `noise_survey.py` | Part A: κ's, measured slopes, g*, P at g = 10⁻³, for both channels; makes `figures/survey.png` |
| `robust_search.py` | Part B: maximise privacy subject to PPT and λ_min(Choi) ≥ μ, starting from the baseline |
| `robust_check.py` | Part B: table, κ's of the designed channel, effective coefficients; makes `figures/robust.png` |
| `results/survey_table.md` | Full survey table (both channels, all models) |
| `results/*.json`, `results/robust_kraus_*.npy` | Raw results and designed channels |
| `results/*_output.txt` | Reference outputs |

## How to run

From this folder:

```bash
python noise_survey.py                     # ~10 s
python robust_check.py                     # ~20 s (uses saved channels)
python robust_search.py 1e-4 2e-4 3e-4 4e-4   # ~2 min per value (reruns the search)
```

Uses `../common/qtools.py`, `../04_noise_fragility/expansion.py` and the saved
Step 2 optimum in `../03_beyond_the_family/results/`.
