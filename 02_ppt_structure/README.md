# 02 · Step 1: the PPT structure of the paper's channel family

**Question.** Why is the paper's four-dimensional Horodecki channel PPT, and
is it an isolated PPT point within its natural family N_{q,θ}?

**Answer.** We computed the spectrum of the partially transposed Choi matrix of
every member of the family in closed form and proved (Theorem 1 in
[`notes.md`](notes.md)):

> N_{q,θ} is PPT **if and only if** q = 2 − √2 and θ ≡ π/8 (mod π/4).

Two competing conditions meet at exactly one point, which is where the paper's
value q = √2/(1+√2) comes from. Every member of the family is nevertheless
perfectly private for the paper's ensemble (I(X;E) = 0, I(X;B) = 1 − h(q)).
The proof also explains exactly why the printed sign of M₁ breaks PPT.

![PPT region](figures/ppt_region.png)

## Files

| File | What it is |
|---|---|
| [`notes.md`](notes.md) | The full derivation: Choi decomposition, block form of the partial transpose, spectrum, Theorem 1, corollaries |
| `ppt_family_symbolic.py` | Exact (SymPy) verification of every equation in the notes, checks [1]–[6] |
| `ppt_family_numeric.py` | Independent floating-point cross-check, checks [1]–[3], and makes the figure |
| `expected_output_symbolic.txt` | Reference output of the symbolic script |
| `expected_output_numeric.txt` | Reference output of the numeric script |
| `figures/ppt_region.png` | (a) the two PPT constraints meeting at one point; (b) smallest eigenvalue of the partial transpose over the family; (c) private information across the family |

## How to run

From this folder:

```bash
python ppt_family_symbolic.py     # about 5 seconds; every line should end in True
python ppt_family_numeric.py      # about 2 seconds; also regenerates the figure
```

Both use [`../common/qtools.py`](../common/qtools.py) (the numeric script) or
SymPy only (the symbolic script).

## Notation in the figure

In panel (a), m(θ) = max(|cos 2θ|, |sin 2θ|). "K_even" and "K_odd" are the two
key sectors of the partially transposed Choi matrix: the key pair in
{|00⟩, |11⟩} or in {|01⟩, |10⟩} (Eq. 6 of the notes).
