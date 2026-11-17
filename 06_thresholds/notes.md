# Step 5 · Sharper thresholds: the erasure and non-convexity windows

## Summary

Our reproduction gave two "windows" for the paper's example: superactivation
survives erasure probabilities up to $\varepsilon^*=0.5054$, and a flagged mixture
of the two zero-capacity channels has positive capacity for $p<p^*=0.0440$
(with the exact two-copy term). We asked whether better inputs widen them.

1. **Better inputs do not help.** For the paper's channel, multi-start searches
   over general inputs find nothing better than the paper's own input, for
   either window ($\varepsilon^*=0.505394$ vs $0.505393$; $p^*=0.044045$ exactly).
   Above $p^*$, no input found gives positive coherent information.
2. **A better channel does.** With the Step 2 optimum (a certified PPT channel),
   the non-convexity window widens by **46%**, to $p<0.0643$, and the erasure
   window to $\varepsilon<0.5066$, both with the paper's input.
3. **Why the erasure window is so narrow.** The threshold is
   $\varepsilon^*=H(R|E)/\big(H(R|E)+H(R|B)\big)$. Both conditional entropies are
   close to 1 because Bob's key is very noisy, and PPT forces that noise (Step 1).

---

## 1. The erasure window

For a pure input on $RAC$, with $A$ into the channel $\mathcal N$, $C$ into an
erasure channel $\mathcal A_\varepsilon$ and $R$ kept by Alice, the branch formula
from the paper's proof (now with weights $1-\varepsilon$ and $\varepsilon$) and
purity of the state on $RBEC$ ($H(BC)=H(RE)$, $H(EC)=H(RB)$) give

$$
I_c(\mathcal N\otimes\mathcal A_\varepsilon)=(1-\varepsilon)\,H(R|E)-\varepsilon\,H(R|B),
\qquad
\varepsilon^*=\frac{H(R|E)}{H(R|E)+H(R|B)} .
$$

Both conditional entropies are evaluated with $C$ traced out, so only the state
$\rho^{RA}$ matters ($C$ just has to purify it). Two remarks:

- For a PPT channel, $H(R|B)=-I(R\rangle B)\ge0$ for every input, because the
  channel has no coherent information. So $\varepsilon^*<1$ always.
- For the paper's input, $R=X$ is the key: $H(X|E)=1$ (the environment learns
  nothing) and $H(X|B)=h(q)\approx0.979$ (the key is very noisy). Hence
  $\varepsilon^*=1/(1+h(q))$. A wide window would need Bob to know the key well
  ($q$ far from ½), and Step 1 showed PPT forces $q=2-\sqrt2$, close to ½.

**Search.** L-BFGS-B over $\psi[r,a,c]$ with $|C|=4$ (the paper's erasure
dimension), $r=4$ and $8$: the paper's input plus 30 random starts per $r$ for
the paper's channel; the paper's input plus 4 random starts for the Step 2 optimum
(it is slow, with a 24-dimensional environment).

| channel | paper's input | best input found | H(R\|E), H(R\|B) at the best |
|---|---|---|---|
| paper's channel | 0.505393 | 0.505394 | 0.9956, 0.9744 |
| Step 2 optimum | 0.506579 | 0.506590 | 0.9681, 0.9429 |

Random starts almost always stop at $\varepsilon^*=0.5$ (inputs with no private
structure); only one or two per run escape. A search that ignored the paper's
input would wrongly conclude that there is no window at all.

## 2. The non-convexity window

For two uses of the flagged mixture
$\mathcal M_p=p\,\mathcal N\otimes|0\rangle\langle0|+(1-p)\,\mathcal A_e\otimes|1\rangle\langle1|$
on a general pure input (A into the first use, C into the second, R kept), the
four-branch expansion and $I_c(\mathcal A_e\otimes\mathcal A_e)=0$ give

$$
I_c(\mathcal M_p\otimes\mathcal M_p)=p^2J+2p(1-p)\bar I,\qquad
J=I_c(\mathcal N\otimes\mathcal N),\quad
\bar I=\tfrac12\big[I_c(\mathcal N\otimes\mathcal A_e)+I_c(\mathcal A_e\otimes\mathcal N)\big],
$$

so the window is $p<p^*=2\bar I/(2\bar I-J)$ when $\bar I>0>J$. (For the paper's
input, which is symmetric under $A\leftrightarrow C$, $\bar I$ is the single cross
term and this is our earlier $p<0.044$.)

**Search (paper's channel).** Two complementary tests, with $r=4$:

- *Maximise $p^*$ directly* from the paper's input and 7 random starts: the paper's
  input stays at $p^*=0.044045$; every random start collapses to the trivial input
  ($J=\bar I=0$).
- *Fixed-$p$ test:* at $p=0.040,0.044,0.046,0.05,0.06$, maximise
  $I_c(\mathcal M_p\otimes\mathcal M_p)$ from the paper's input and 12 random
  starts each. Below $p^*$ the maximum is exactly the paper's input's value
  ($7.84\times10^{-5}$ at $p=0.040$); above it, the best is either negative
  (paper's input) or zero to numerical precision (trivial input).

So within two uses, no input found beats the paper's. With the **Step 2 optimum**
and the paper's input, $J=-0.377$ (less negative than $-0.463$) and
$\bar I=0.01295$ (larger than $0.01067$), giving $p^*=0.0643$.

![thresholds](figures/thresholds.png)

## 3. Results

| window | paper's channel, paper's input | best input found (paper's channel) | Step 2 optimum, paper's input |
|---|---|---|---|
| erasure, ε* | 0.505393 | 0.505394 | **0.506579** (best input 0.506590) |
| non-convexity, p* | 0.044045 | 0.044045 | **0.064289** |

## 4. Caveats

- **Two channel uses only.** More uses with entangled inputs could widen the
  non-convexity window further; we have not explored that.
- **Local searches.** These are numerical searches, not proofs of optimality; the
  landscape is very flat (most random starts fail), so a better input could exist
  that we did not find.
- **Fixed dimensions.** Erasure input of dimension 4; reference of dimension 4 or 8.

## 5. How each claim is verified

| Claim | Where |
|---|---|
| Formulas for ε* and p* reproduce the known values (0.505393, 0.044045) | `summary.py` |
| Erasure-window search | `optimize_erasure.py` → `results/erasure.json`, `results/erasure_output.txt` |
| Non-convexity search and fixed-p test | `optimize_nonconvexity.py` → `results/nonconvexity.json`, `results/nonconvexity_output.txt` |
| Step 2 optimum's windows; figure | `summary.py` → `results/summary.json`, `figures/thresholds.png` |
