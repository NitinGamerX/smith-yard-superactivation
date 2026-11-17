# Superactivation of Quantum Capacity: Fine-Tuning and Noise Fragility

Course project for **Quantum Information Science**, built on

> G. Smith and J. Yard, *Quantum Communication With Zero-Capacity Channels*,
> Science **321**, 1812 (2008), [arXiv:0807.4935](https://arxiv.org/abs/0807.4935).

The paper shows that two quantum channels with zero quantum capacity, a PPT
("Horodecki") channel with positive private capacity and a 50% erasure channel,
have positive quantum capacity when used together (*superactivation*).

This repository contains

1. an independent **numerical reproduction** of every quantitative claim in the
   paper's supporting material (which uncovered a sign typo in one Kraus operator), and
2. our **follow-up work** on the paper's explicit four-dimensional example: why it
   is positive under partial transpose (PPT), how finely tuned it is, and how
   fragile its superactivation rate is under noise.

**Group:** `[Group Name]`

| Name | Roll number | Email |
|---|---|---|
| `[Member 1]` | `[Roll]` | `[email]` |
| `[Member 2]` | `[Roll]` | `[email]` |
| `[Member 3]` | `[Roll]` | `[email]` |

---

## Repository structure

```
smith-yard-superactivation/
├── README.md                  <- you are here
├── requirements.txt           <- Python dependencies
├── docs/
│   └── ROADMAP.md             <- the plan, step by step, with status
├── 01_reproduction/           <- Step 0: reproduce the paper's numbers
│   ├── README.md
│   ├── superactivation_numerics.py
│   └── expected_output.txt
└── report/                    <- written reports
    ├── README.md
    ├── intermediate_report.tex
    └── intermediate_report.pdf
```

Each later step of the project gets its own numbered folder
(`02_...`, `03_...`) with its own README, added as the work is done.
See [`docs/ROADMAP.md`](docs/ROADMAP.md) for the full plan.

## Setup

Requires Python 3.10 or newer.

```bash
git clone <this-repo-url>
cd smith-yard-superactivation
python -m venv .venv
source .venv/bin/activate          # on Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Quick start

```bash
cd 01_reproduction
python superactivation_numerics.py
```

This takes about 15 seconds and should print the same numbers as
[`01_reproduction/expected_output.txt`](01_reproduction/expected_output.txt).

## Results so far

| Claim | Paper | Our result |
|---|---|---|
| 4-dim Horodecki channel is PPT | yes | **No as printed**; yes once the sign of one entry of M₁ is corrected |
| Private information of the stated ensemble | > 0.02 | exactly 1 − h(q) = 0.021340, with I(X;E) = 0 |
| Q(N_H ⊗ A_e) | > 0.01 | ≥ 0.010670 |
| Non-convexity range | p < 0.0041 | p < 0.0440 using the exact two-copy term |
| Erasure tolerance (paper's input) | (ε = 1/2) | superactivation persists for ε < 0.5054 |

Conventions used throughout: logarithms base 2; two-qubit inputs ordered
key ⊗ shield (A₁ ⊗ A₂); the sign-corrected M₁ = ½ diag(√(2−√2), −√(2+√2)).
