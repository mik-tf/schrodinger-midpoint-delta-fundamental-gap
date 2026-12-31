---
title: "Why a midpoint barrier keeps the flat string's gap smallest for convex potentials with clamped or free ends: an introduction to fundamental gaps with a point interaction"
description: "A plain-language introduction to the paper: placing a repulsive point barrier at the center of a vibrating string creates an upward kink in the lowest tone, breaking the usual log-concavity argument, yet any convex external potential still widens the gap between the first two tones."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Fundamental gaps with a point barrier"
---

**Abstract.** A vibrating string on an interval has a ladder of pure tones whose energies climb to infinity. The distance between the first two energies is the fundamental gap. When the string sits in a bowl-shaped potential, it has long been known that flattening the bowl never increases the gap: the flat string has the smallest gap of all. What happens if a thin repulsive pin, a point barrier, presses against the exact center of the string? The barrier bends the lowest standing wave into a sharp V-shaped cusp at the midpoint, breaking the classical concavity proof used for smooth potentials. This text explains why the flat string still keeps the smallest fundamental gap for every repulsive midpoint barrier, whether the ends are clamped or free, and why an attractive well at the midpoint can behave differently. It accompanies a research paper that contains the proofs.

**Keywords.** fundamental gap; vibrating string; point interaction; delta barrier; convex potential; Dirichlet and Neumann boundary conditions.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822266](https://doi.org/10.5281/zenodo.25822266). This text is licensed under CC BY 4.0.*

# The two lowest tones of a string {#sec.tones}

Imagine a string stretched from $-1$ to $1$. It may have clamped ends that cannot move (Dirichlet boundary conditions) or sliding ends that remain horizontal at the walls (Neumann boundary conditions). In quantum mechanics, the allowed stationary states of a particle in this box solve the one-dimensional Schrödinger equation
$$-u''(x) + V(x)u(x) = \lambda\,u(x),$$
where $V(x)$ is a background potential energy and $\lambda$ is the energy of the state. The lowest two energies $\lambda_1 < \lambda_2$ determine the fundamental gap
$$G(V) = \lambda_2 - \lambda_1.$$
In physical terms, $G(V)$ is the smallest packet of energy needed to lift the system from its ground state to its first excited state.

For a flat floor $V(x) = 0$ with clamped ends, the ground state is a single arch $\cos(\pi x / 2)$ with energy $\pi^2 / 4$, and the first excited state is a full sine wave $\sin(\pi x)$ with energy $\pi^2$. Their gap is $\frac{3}{4}\pi^2$. A celebrated theorem of Lavine [Lav94] says that among all convex potentials $V$ on $[-1, 1]$ (bowls, ramps, or wedges), the flat potential gives the smallest gap:
$$G(V) \ge G(0),$$
with equality only when $V$ is constant. The same sharp bound holds when the ends are free to slide.

# What a midpoint barrier breaks {#sec.barrier}

Now place an infinitely thin repulsive spike of strength $c \ge 0$ at the exact center $x = 0$, so the equation becomes
$$-u''(x) + c\,\delta(x)\,u(x) + V(x)\,u(x) = \lambda\,u(x).$$
Away from $x = 0$ the wave obeys the usual smooth equation, while at $x = 0$ the function stays continuous and its slope jumps upward by $c\,u(0)$:
$$u'(0^+) - u'(0^-) = c\,u(0).$$
Think of a tent pole pushing down or a sharp spring pin resisting displacement right at the center. The lowest state $u_1$ has no choice: it is positive everywhere inside the interval, so $u_1(0) > 0$, and the pin forces an upward V-shaped kink at $x = 0$. The second state $u_2$, by contrast, crosses zero once. When $V = 0$, symmetry forces $u_2(0) = 0$, so the second state has a node right on the pin and ignores the barrier completely. Thus raising $c$ pushes the ground-state energy $\lambda_1(0, c)$ up while leaving $\lambda_2(0, c)$ fixed, shrinking the flat gap $G(0, c)$.

Why does this break the classical proof? In the proof of the fundamental gap conjecture by Andrews and Clutterbuck [AC11], and in related smooth arguments, one uses the fact that for a convex potential with Dirichlet (clamped) boundary conditions, the logarithm of the ground state is concave: $(\ln u_1)'' \le 0$. With a repulsive spike $c > 0$, the slope of $\ln u_1$ jumps upward by $+c$ at $x = 0$, so $\ln u_1$ bends the wrong way right at the center. Log-concavity fails globally.

# Three simple ideas that bypass log-concavity {#sec.ideas}

The research paper proves that $G(V, c) \ge G(0, c)$ holds for all $c \ge 0$, for both clamped and sliding ends, and for every continuous convex potential $V$, with equality only for constant $V$. Instead of log-concavity, the proof uses three elementary steps.

First, fold the tilted ground state $u$ (for a ramp $V(x) = a x$ with $a > 0$) across the center on $[0, 1]$ by forming its even average $s(x) = \frac{1}{2}(u(-x) + u(x))$ and odd difference $d(x) = \frac{1}{2}(u(-x) - u(x))$, and compare $s$ with the flat ground state $p$. Because the ramp pushes the wave to the left, positive reflected Wronskian quantities $W$ (between $u(-x)$ and $u(x)$) and $Z$ (between $s$ and $p$) show that the ratio $s(x)/p(x)$ increases strictly from $x = 0$ toward the endpoint $x = 1$. Since $s$ carries less total weight than $p$ (some of $u$'s weight lives in the odd part $d$), $s(x)/p(x)$ cannot start at or above $1$, forcing $u(0) = s(0) < p(0)$. Figure 1 illustrates this midpoint comparison at $c = 4$ and $a = 8$.

![Left: normalized Dirichlet ground states at barrier strength $c=4$ for the flat potential ($p$, solid blue) and an affine ramp $V(x)=8x$ ($u$, dashed orange). Tilting the floor pushes the ground state away from the center, forcing $u(0) < p(0)$. Right: on the half-interval from $0$ to $1$, the even-average ratio $s(x)/p(x)$ increases strictly, driven by positive reflected Wronskian quantities $W$ and $Z$.](../figures/fig1_profiles_cusp.png){width=96%}

<!-- audio-description
Figure 1 shows two panels for Dirichlet boundary conditions at c = 4. Left: the symmetric flat ground state p(x) has an inward cusp at x = 0 with p(0) = 0.683, whereas the tilted ground state u(x) for V(x) = 8x shifts toward x = -1 and has a smaller midpoint value u(0) = 0.548, marked by an arrow. Right: on the half-interval [0, 1], the ratio s(x)/p(x) increases strictly from below 1 up to x = 1, accompanied by positive scaled Wronskians W and Z.
-->

Second, track how the gap changes as the barrier strength $c$ grows from $0$, keeping the tilt $a$ fixed. Writing $v$ for the normalized second eigenfunction of the tilted ramp (and $v_0$ for the flat second mode, which satisfies $v_0(0) = 0$), the Hellmann-Feynman formula says increasing $c$ raises each eigenvalue at a rate equal to the square of its wave height at the pin: $\partial_c \lambda_j = u_j(0)^2$. Therefore the gap excess $G(a x, c) - G(0, c)$ grows with rate
$$\partial_c [G(a x, c) - G(0, c)] = v(0)^2 + p(0)^2 - u(0)^2 > 0,$$
which is strictly positive because we just proved $u(0) < p(0)$. Integrating from $c = 0$ upward, anchored on Lavine's theorem at $c = 0$, immediately proves that every nonzero ramp beats the flat potential for every $c \ge 0$.

Third, reduce any convex bowl $V$ to a ramp. If we slowly deform $V$ toward a linear ramp inside a compact triangle of convex potentials, the ratio $u_2/u_1$ of the lowest two waves stays strictly monotone right through the midpoint kink. Thus $u_2^2 - u_1^2$ crosses zero at most twice, splitting $[-1, 1]$ into outer high regions and a middle low region. Replacing $V$ slightly toward the straight chord joining the two ends of that middle interval (where each end is either an interior crossing or an endpoint) decreases the gap whenever $V$ is curved, driving the minimum all the way down to a flat potential.

# Why pulling down at the center can flip the rule {#sec.attractive}

One might ask whether an attractive midpoint well $-\gamma \delta(x)$ (with $\gamma > 0$) obeys the same lower bound. For any fixed nonzero tilt, continuity at $c = 0$ preserves positivity for sufficiently small attraction, whereas strong attraction breaks the comparison: once the attractive well is deep enough, the ground state traps itself tightly at $x = 0$ while the second mode spreads across the two halves. Exact rational arithmetic checks show that for a linear tilt $a = 0.01$, the gap drops strictly below $G(0, -\gamma)$ at and above $\gamma = 2.28675$ (clamped ends) and $\gamma = 2.87066$ (sliding ends), near the local curvature threshold estimates $\gamma_D \approx 2.28674838727$ and $\gamma_N \approx 2.87064344279$. The repulsive sign $c \ge 0$ is essential.

# Scope {#sec.scope}

The theorem applies to one-dimensional Schrödinger operators on a finite interval with a repulsive point interaction $c \ge 0$ at the exact midpoint, Dirichlet or Neumann boundary conditions, and any continuous convex potential. Higher-dimensional domains, off-center point interactions, attractive couplings $c < 0$, and non-convex potentials lie outside the scope of the main theorem.

# How the proof is checked {#sec.check}

All spectral preliminaries and the integration of the full three-step argument are written out in the research paper. The five core analytical lemmas behind the three steps (reflected ratio monotonicity, the non-strict core of single-crossing flux positivity, the non-strict core of midpoint trace comparison, barrier-strength integration, and convex chord descent) are formally verified in Lean 4 without `sorry` placeholders or custom axioms. Independent 45-digit Python computations and a zero-libm C99 certifier confirm the eigenvalue brackets, trace inequalities, and non-affine convex gap ratios across tested examples.

# Concluding remarks {#sec.conclusion}

A repulsive barrier at the midpoint of an interval breaks the classical log-concavity route to the fundamental gap inequality, yet the flat potential remains the minimizer among all continuous convex potentials, with equality only when the potential is constant. Folding the ground state across the barrier turns the missing convexity into a midpoint trace inequality, and differentiating in the barrier strength itself replaces fragile tilt derivatives with an explicit positive rate.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*The Sharp Fundamental Gap for One-Dimensional Schrödinger Operators with Repulsive Midpoint Point Interaction, Convex Potentials, and Dirichlet or Neumann Boundary Conditions*, Michaël Perreault. Research paper, version 1.0, 2026-12-29 (in the same archive as this text). It contains the exact statements, the proofs, the Lean project and the scripts.

# References {#sec.refs .unnumbered}

- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), no. 3, 899-916, doi:10.1090/S0894-0347-2011-00699-1, arXiv:1006.1686.
- **[Lav94]** R. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), no. 3, 815-821, doi:10.1090/S0002-9939-1994-1185270-4.
