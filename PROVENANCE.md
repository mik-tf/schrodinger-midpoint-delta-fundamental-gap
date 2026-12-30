# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-29 | v1.0 | Initial formulation, 3-step analytical proof, Lean 4 Core + Challenge.lean, 45-digit Python verifier, zero-libm C99 certifier, figures, paper and intro |
| 2026-12-29 | r2 | Addressed Round 1 cross-family referee findings: exact prose/Lean boundary alignment, type-(a)/(B) Kato proof, C99 outward enclosures, Cauchy attractive tail/index check, and figure polish |
| 2026-12-29 | r3 | Addressed Round 2 referee findings: C^1 tangent extension wording, Remark 2 basis/bracket details, C99 trig rounding bound and Neumann bracket tightening, Table 1 precision and scope wording |

## Authorship

- Idea and mathematical direction: Michaël Perreault (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`), checked by an independent cross-family referee.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 1 (Simplicity, positivity, single node) | new | Sobolev/KLMN 1D spectral ODE theory outside current Mathlib scope | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 2 (Hellmann-Feynman and Lipschitz continuity) | new | Holomorphic type-(a)/(B) perturbation theory and min-max outside Mathlib scope | ChatGPT (OpenAI), Grok (xAI) |
| Proposition 1 (Free spectrum equations) | new | Explicit transcendental matching at V = 0; verified numerically to 7e-46 in Python and 1e-11 in C99 | ChatGPT (OpenAI), Grok (xAI) |
| Folded tangent extension at x = 0 and strict clauses of Lemmas 4 and 5 | new | C^1 extension of l, r to x < 0 by right-hand tangent for HasDerivAt at 0, strict Z > 0 on (0, 1), and strict s(0) < p(0) under strict integral deficit (Lean proves weak cores) | ChatGPT (OpenAI), Grok (xAI) |
| Proposition 2 (Strict midpoint trace u(0) < p(0)) | new | Application of Lemmas 3-5 to 1D ODE eigenfunctions; verified in Python and C99 | ChatGPT (OpenAI), Grok (xAI) |
| Proposition 3 (Strict affine gap comparison) | new | Integration of Hellmann-Feynman rate (12) anchored on c = 0; verified in Python | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 8 (Sign pattern of u_2^2 - u_1^2) | new | Wronskian continuity across delta barrier and nodal monotonicity | ChatGPT (OpenAI), Grok (xAI) |
| Theorem 1 (Compact chord descent, uniform limit, equality case) and Corollary 1 | new | Spectral continuity and compact optimization over triangle T_M | ChatGPT (OpenAI), Grok (xAI) |
| Remark 2 (Attractive c < 0 continuation, Cauchy tail < 10^-52, mode isolation, curvature roots) | new | Continuation to c < 0, Cauchy disk bound on deg-100 Taylor series, rational brackets, and 45-digit curvature root estimates | ChatGPT (OpenAI), Grok (xAI) |
| Lavine (1994) / Andrews-Clutterbuck-Hauer (2021) c = 0 comparison | cited | Published baseline theorem g(a, 0) > g(0, 0) | ChatGPT (OpenAI), Grok (xAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited (proof bodies and intermediate estimates checked): [AC11] (arXiv:1006.1686), [ACH20] (arXiv:2002.06900), [AK20] (arXiv:2006.00308), [Lav94] (doi:10.1090/S0002-9939-1994-1185270-4), [AB89] (doi:10.1090/S0002-9939-1989-0942630-x), [AEHK24] (arXiv:2401.04344), [AGHH05]
- Scope note: Inspected full proof bodies and intermediate estimates of the cited literature, not merely title/abstract keyword searches.
- Verdict: CLEAR
