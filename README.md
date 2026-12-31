# The Sharp Fundamental Gap for One-Dimensional Schrödinger Operators with Repulsive Midpoint Point Interaction, Convex Potentials, and Dirichlet or Neumann Boundary Conditions

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31. (DOI: [10.5281/zenodo.25822266](https://doi.org/10.5281/zenodo.25822266))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822266.svg)](https://doi.org/10.5281/zenodo.25822266)

Consider the one-dimensional Schrödinger operator `H(V, c) = -d^2/dx^2 + c delta(x) + V(x)` on `[-1, 1]` with repulsive midpoint point interaction `c >= 0`, either Dirichlet (`u(+-1) = 0`) or Neumann (`u'(+-1) = 0`) boundary conditions, and continuous convex potential `V`. We prove that the fundamental gap `G(V, c) = lambda_2(V, c) - lambda_1(V, c)` satisfies `G(V, c) >= G(0, c)`, with equality if and only if `V` is constant on `[-1, 1]`.

## Main results

- **Sharp repulsive gap bound.** For all `c >= 0`, both Dirichlet and Neumann boundary conditions, and every continuous convex `V` on `[-1, 1]`, `G(V, c) >= G(0, c)`, with strict inequality whenever `V` is non-constant (including every nonzero affine tilt `V(x) = a x` when `c > 0`).
- **Proof bypassing log-concavity.** For `c > 0`, the ground state has an upward derivative jump `u'(0+) - u'(0-) = c u(0) > 0` and is not log-concave. The proof instead combines reflected Wronskian midpoint trace comparison (`u(0) < p(0)`), Hellmann-Feynman integration in `c` anchored at `c = 0`, and compact two-moment convex chord descent.
- **Attractive contrast.** Exact rational brackets show that for attractive couplings (`c = -gamma < 0`) at and above the test couplings `gamma = 2.28675` (Dirichlet) and `gamma = 2.87066` (Neumann), near the curvature estimates `gamma_D ≈ 2.28674838727` and `gamma_N ≈ 2.87064344279`, the linear tilt `a = 0.01` strictly lowers the fundamental gap below the flat value.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `schrodinger-midpoint-delta-fundamental-gap.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 with compact `Challenge.lean` |
| `code/` | 45-digit Python verifier, zero-libm C99 certifier, and figure script |
| `figures/` | the three figures, as PDF and PNG |
| `results/` | outputs of the numerical, C99, and Lean checks, and file checksums |
| `PROVENANCE.md` | how the paper was made and what has not been done |

## Verification

```
pip install -r code/requirements.txt
make check      # 45-digit mpmath/numpy verification
make c99        # zero-libm C99 certifier (-O0 == -O2 == UBSan, FMA=0, 3 sabotage controls)
make figures    # redraws the figures
make pdf        # needs mdtexpdf
make lean       # needs elan; builds MidpointDeltaGap, AxiomsCheck, and leanchecker
```

The Lean 4 project builds without `sorry` and without custom axioms, proving the five core analytical theorems (`reflected_ratio_order`, `single_crossing_flux`, `midpoint_trace_le`, `affine_gap_compare`, `convex_chord_descent`) verified against `lean/Challenge.lean`. Operator-theoretic preliminaries and the regular `c = 0` comparison theorem are explicit hypotheses documented in the paper.

## Cite as

Michaël Perreault, *The Sharp Fundamental Gap for One-Dimensional Schrödinger Operators with Repulsive Midpoint Point Interaction, Convex Potentials, and Dirichlet or Neumann Boundary Conditions*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
