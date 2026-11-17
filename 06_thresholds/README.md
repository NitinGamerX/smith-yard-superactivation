# 06 · Step 5: sharper thresholds — the erasure and non-convexity windows

**Question.** Can better inputs widen the two windows found in our reproduction:
superactivation up to erasure probability ε* = 0.5054, and non-convexity for
mixing probability p < 0.044?

**Answers** (details in [`notes.md`](notes.md)):

1. **Not by changing the input.** For the paper's channel, searches over general
   inputs find nothing better than the paper's own input for either window.
2. **Yes by changing the channel.** With the Step 2 optimum (certified PPT), the
   non-convexity window widens by 46% to **p < 0.0643**, and the erasure window to
   **ε < 0.5066**.
3. **Why the erasure window is narrow:** ε* = H(R|E) / (H(R|E) + H(R|B)), and both
   are near 1 because the key Bob receives is very noisy, which PPT forces (Step 1).

![thresholds](figures/thresholds.png)

## Files

| File | What it is |
|---|---|
| [`notes.md`](notes.md) | Derivations of ε*(ψ) and p*(ψ), the searches, results, caveats |
| `thresholds.py` | Coherent informations of channel pairs on a general input; ε* and p* as functions of the input |
| `optimize_erasure.py` | Multi-start search for the widest erasure window (both channels) |
| `optimize_nonconvexity.py` | Multi-start search for the widest non-convexity window; `--fixed-p` test |
| `summary.py` | Both windows for both channels; makes the figure |
| `results/*.json`, `results/*_output.txt` | Raw results and reference outputs |
| `results/best_input_*.npy` | Best inputs found (arrays ψ[r, a, c]) |

## How to run

From this folder:

```bash
python summary.py                              # ~30 s, uses the saved results
python optimize_nonconvexity.py 6 --fixed-p    # ~3 min
python optimize_erasure.py paper               # ~2 min
python optimize_erasure.py step2_optimum       # ~1.5 min
```
