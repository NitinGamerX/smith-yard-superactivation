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
├── common/
│   ├── README.md
│   └── qtools.py              <- shared numerical tools (Steps 1+)
├── 01_reproduction/           <- Step 0: reproduce the paper's numbers
│   ├── README.md
│   ├── superactivation_numerics.py
│   └── expected_output.txt
├── 02_ppt_structure/          <- Step 1: why the example is PPT
│   ├── README.md
│   ├── notes.md               <- derivation and Theorem 1
│   ├── ppt_family_symbolic.py
│   ├── ppt_family_numeric.py
│   ├── expected_output_symbolic.txt
│   ├── expected_output_numeric.txt
│   └── figures/ppt_region.png
├── 03_beyond_the_family/      <- Step 2: how much PPT margin a private channel can have
│   ├── README.md
│   ├── notes.md               <- Theorem 2, the frontier, findings
│   ├── keyshield.py, frontier_search.py, verify_best.py, make_figures.py
│   ├── results/               <- certified channels and the frontier table
│   └── figures/frontier.png
├── 04_noise_fragility/        <- Step 3: why superactivation is fragile under noise
│   ├── README.md
│   ├── notes.md               <- Lemma 1, Theorem 3, the paper's channel
│   ├── expansion.py, fragility_analysis.py
│   ├── results/
│   └── figures/fragility.png
├── 05_noise_models/           <- Step 4: 19 noise models; can robustness be bought?
│   ├── README.md
│   ├── notes.md               <- Lemma 1′, survey, robustness search
│   ├── noise_models.py, noise_survey_models.py, noise_survey.py, robust_search.py, robust_check.py
│   ├── results/
│   └── figures/survey.png, figures/robust.png
├── 06_thresholds/             <- Step 5: the erasure and non-convexity windows
│   ├── README.md
│   ├── notes.md
│   ├── thresholds.py, optimize_erasure.py, optimize_nonconvexity.py, summary.py
│   ├── results/
│   └── figures/thresholds.png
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

Each step folder has a README saying how to run it and an `expected_output*.txt`
to compare against. For example:

```bash
cd 01_reproduction && python superactivation_numerics.py     # ~15 s
cd ../02_ppt_structure && python ppt_family_symbolic.py      # ~5 s
```

## Results so far

| Claim | Paper | Our result |
|---|---|---|
| 4-dim Horodecki channel is PPT | yes | **No as printed**; yes once the sign of one entry of M₁ is corrected |
| Private information of the stated ensemble | > 0.02 | exactly 1 − h(q) = 0.021340, with I(X;E) = 0 |
| Q(N_H ⊗ A_e) | > 0.01 | ≥ 0.010670 |
| Non-convexity range | p < 0.0041 | p < 0.0440 using the exact two-copy term; **p < 0.0643** with the Step 2 channel (Step 5) |
| Erasure tolerance | (ε = 1/2) | superactivation persists for ε < 0.5054; no input does better; ε < 0.5066 with the Step 2 channel (Step 5) |
| Is the example's PPT property robust? | (not discussed) | **No.** In its family N_{q,θ} it is PPT only at (2 − √2, π/8): proved in closed form (Step 1) |
| Best 4-dim superactivation rate (with a 4-dim erasure channel) | 0.01067 | **0.01295** for a PPT channel in a broader key/shield family (Step 2, certified) |
| Largest PPT margin that keeps privacy | (not discussed) | 1.2 × 10⁻³ in the key/shield family vs 3.25 × 10⁻⁴ for the paper's channel plus noise (Step 2) |
| Why superactivation is fragile under noise | (not discussed) | P(δ) = 0.02134 − (3/8) δ log₂(1/δ) + O(δ): infinite initial slope, caused by rank deficiency of the environment's states (Step 3, Theorem 3) |
| Which noise is worst | (not discussed) | All 19 models tested are fragile; dephasing on the key worst (coefficient 1, privacy gone at 0.2% noise), amplitude damping mildest (Step 4) |

Conventions used throughout: logarithms base 2; two-qubit inputs ordered
key ⊗ shield (A₁ ⊗ A₂); the sign-corrected M₁ = ½ diag(√(2−√2), −√(2+√2)).
