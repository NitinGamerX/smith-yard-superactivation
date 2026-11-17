# common · shared tools

`qtools.py` holds the small numerical toolkit shared by every step from Step 1
onwards: entropies, the Holevo quantity, applying a channel and its complement
from Kraus operators, Choi matrices and partial transposes, and the paper's
channel family N_{q,θ}.

Scripts in the step folders import it with

```python
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
import qtools as qt
```

`01_reproduction/superactivation_numerics.py` is deliberately self-contained and
does **not** use this module, so that it matches the listing in the intermediate
report exactly.

## Contents

| Function | What it does |
|---|---|
| `entropy(rho)`, `h2(p)` | von Neumann and binary entropy (bits) |
| `holevo(states, probs)` | Holevo quantity of an ensemble |
| `apply(kraus, rho)` | channel output |
| `complement(kraus, rho)` | complementary channel output (the environment's state) |
| `choi(kraus)` | normalised Choi state, ordered reference ⊗ output |
| `partial_transpose_output(J, d_in, d_out)` | partial transpose on the output |
| `min_pt_eigenvalue(kraus)` | smallest eigenvalue of the partially transposed Choi matrix |
| `family_kraus(q, theta, printed_sign=False)` | the family N_{q,θ}; the paper's channel is (2 − √2, π/8) |
| `paper_ensemble()` | ρ_x = \|x⟩⟨x\| ⊗ I/2 |
| `private_information(kraus, states)` | (I(X;B), I(X;E)) |
