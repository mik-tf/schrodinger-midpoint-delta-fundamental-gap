---
title: "The Sharp Fundamental Gap for One-Dimensional Schrödinger Operators with Repulsive Midpoint Point Interaction, Convex Potentials, and Dirichlet or Neumann Boundary Conditions"
description: "For a one-dimensional Schrödinger operator on [-1, 1] with repulsive midpoint Dirac interaction +c delta(x) (c >= 0), Dirichlet or Neumann boundary conditions, and continuous convex potential V, the fundamental gap satisfies G(V, c) >= G(0, c), with equality if and only if V is constant."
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
header_title: "Sharp fundamental gap with midpoint delta interaction"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $H(V, c) = -\frac{d^2}{dx^2} + c\delta(x) + V(x)$ on $[-1, 1]$ with a repulsive midpoint point interaction $c \ge 0$, either Dirichlet ($u(\pm 1) = 0$) or Neumann ($u'(\pm 1) = 0$) boundary conditions, and a continuous convex potential $V \in C([-1, 1])$. We prove that the fundamental gap $G(V, c) := \lambda_2(V, c) - \lambda_1(V, c)$ satisfies $G(V, c) \ge G(0, c)$, with equality if and only if $V$ is constant on $[-1, 1]$. Whenever $c > 0$, the ground state $u_1$ has an upward derivative jump $u_1'(0^+) - u_1'(0^-) = c u_1(0) > 0$, so $(\ln u_1)'$ jumps upward at $x = 0$ and log-concavity fails globally. We bypass log-concavity via a three-step argument: (1) reflected Wronskian comparison on $[0, 1]$, proving that the normalized ground state for an affine tilt $V(x) = ax$ ($a > 0$) has strictly smaller midpoint value than the flat ground state, $u(0) < p(0)$; (2) Hellmann-Feynman differentiation and integration in the barrier strength $c \in [0, \infty)$, anchored at $c = 0$ on the regular comparison theorem of Lavine and of Andrews, Clutterbuck, and Hauer, which yields strict affine minimality $G(ax, c) > G(0, c)$ for all $a \neq 0$ and $c \ge 0$ without requiring tilt monotonicity; and (3) compact two-moment convex chord descent reducing arbitrary continuous convex potentials to affine tilts and characterizing the constant equality case. By contrast, exact rational Taylor brackets show that the inequality fails in the attractive regime $c = -\gamma < 0$ above explicit test couplings. Five core real-variable lemmas underlying the three steps are formalized in Lean 4 without `sorry` or custom axioms, accompanied by a 45-digit working-precision Python verification suite and a zero-libm C99 certifier.

**Keywords.** fundamental gap, Schrödinger operator, point interaction, delta potential, convex potential, Dirichlet boundary conditions, Neumann boundary conditions.

**MSC 2020.** 34L15 (primary); 34B24, 35P15, 81Q10 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822266](https://doi.org/10.5281/zenodo.25822266). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}{Proposition}
\theoremstyle{remark}
\newtheorem{remark}{Remark}
```

# Introduction {#sec.intro}

## Setup and main result {#sec.setup}

Throughout, all potentials and eigenfunction representatives are taken real-valued. For a coupling constant $c \in \mathbb{R}$ and a continuous potential $V \in C([-1, 1])$, consider the quadratic form
$$q_{V,c}[u] := \int_{-1}^1 \big(|u'(x)|^2 + V(x)|u(x)|^2\big)\,dx + c\,|u(0)|^2 \tag{1}$$
on $L^2(-1, 1)$ with form domain $\mathcal{D}_D = H_0^1(-1, 1)$ (Dirichlet boundary conditions, $u(\pm 1) = 0$) or $\mathcal{D}_N = H^1(-1, 1)$ (Neumann boundary conditions). By the one-dimensional Sobolev inequality $\|u\|_{L^\infty(-1,1)}^2 \le \varepsilon \|u'\|_{L^2(-1,1)}^2 + C_\varepsilon \|u\|_{L^2(-1,1)}^2$ valid for every $\varepsilon > 0$, point evaluation at $x = 0$ is infinitesimally form-bounded with respect to $\int_{-1}^1 |u'|^2\,dx$, and multiplication by $V \in C([-1, 1])$ is bounded. By the KLMN theorem [Kat95], $q_{V,c}$ is closed and bounded from below, and defines a unique self-adjoint operator $H(V, c)$ on $L^2(-1, 1)$ whose shifted form norm is equivalent to the $\mathcal{D}_*$ norm; compact embedding into $L^2(-1, 1)$ gives compact resolvent and discrete real spectrum $\lambda_1(V, c) < \lambda_2(V, c) \le \lambda_3(V, c) \le \dots$.

Functions $u \in \mathrm{Dom}(H(V, c))$ belong to $\mathcal{D}_* \cap H^2((-1, 0) \cup (0, 1))$ ($* \in \{D, N\}$), satisfy $(H(V, c) u)(x) = -u''(x) + V(x) u(x)$ on $(-1, 0) \cup (0, 1)$, obey the operator-domain endpoint condition $u(\pm 1) = 0$ (Dirichlet) or $u'(\pm 1) = 0$ (Neumann), and satisfy the point-interaction matching condition [AGHH05]
$$u(0^+) = u(0^-) = u(0), \qquad u'(0^+) - u'(0^-) = c\,u(0), \tag{2}$$
which follows by integrating the weak relation $q_{V,c}(u, \varphi) = (H(V, c)u, \varphi)_{L^2}$ by parts on $(-1, 0)$ and $(0, 1)$ against test functions $\varphi \in \mathcal{D}_*$. Define the fundamental gap
$$G(V, c) := \lambda_2(V, c) - \lambda_1(V, c), \qquad g(a, c) := G(a x, c). \tag{3}$$
The main theorem of this paper establishes that, whenever the midpoint interaction is repulsive ($c \ge 0$), the flat potential minimizes the fundamental gap over all continuous convex potentials, with equality if and only if $V$ is constant.

```{=latex}
\begin{theorem}[Sharp repulsive fundamental gap]\label{thm:main}
```

Let $c \ge 0$ and let $V \in C([-1, 1])$ be convex. For either Dirichlet or Neumann boundary conditions on $[-1, 1]$,
$$G(V, c) \ge G(0, c), \tag{4}$$
with equality if and only if $V$ is constant on $[-1, 1]$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
-->

Translating and rescaling $[-1, 1]$ to any bounded interval $[a_0, b_0]$ of length $D = b_0 - a_0 > 0$ with midpoint $x_0 = (a_0 + b_0)/2$ yields the corresponding comparison on $[a_0, b_0]$.

```{=latex}
\begin{corollary}[Arbitrary bounded intervals]\label{cor:interval}
```

Let $I = [a_0, b_0]$ be a bounded interval of length $D = b_0 - a_0 > 0$ with midpoint $x_0 = (a_0 + b_0)/2$, let $c \ge 0$, and let $V \in C([a_0, b_0])$ be convex. For either Dirichlet or Neumann boundary conditions on $I$, the fundamental gap $G_I(V, c)$ of $-\frac{d^2}{dx^2} + c\delta(x - x_0) + V(x)$ satisfies $G_I(V, c) \ge G_I(0, c)$, with equality if and only if $V$ is constant on $I$.

```{=latex}
\end{corollary}
```

<!-- statement
id: cor.interval
label: PROVED
-->

*Proof of Corollary \ref{cor:interval}.* Under the affine change of variable $x = x_0 + \frac{D}{2}y$ for $y \in [-1, 1]$, the operator $-\frac{d^2}{dx^2} + c\delta(x - x_0) + V(x)$ on $L^2(I)$ is unitarily equivalent to $\frac{4}{D^2}\big(-\frac{d^2}{dy^2} + \tilde{c}\delta(y) + \tilde{V}(y)\big)$ on $L^2(-1, 1)$, where $\tilde{c} = \frac{D}{2}c \ge 0$ and $\tilde{V}(y) = \frac{D^2}{4}V(x_0 + \frac{D}{2}y) \in C([-1, 1])$ is convex. Theorem \ref{thm:main} therefore applies directly. $\square$

The reference gap $G(0, c) = g(0, c)$ at $V \equiv 0$ is given explicitly by the lowest even and odd modes on $[-1, 1]$.

```{=latex}
\begin{proposition}[Free spectrum with repulsive midpoint interaction]\label{prop:free}
```

Let $c \ge 0$. For $V \equiv 0$ on $[-1, 1]$, the first two eigenvalues and the sharp lower bound $g(0, c) = \lambda_2(0, c) - \lambda_1(0, c)$ are as follows.

1. **Dirichlet:** $\lambda_2(0, c) = \pi^2$ with odd eigenfunction $\sin(\pi x)$, and $\lambda_1(0, c) = k_1^2 \in [\pi^2/4, \pi^2)$ where $k_1 \in [\pi/2, \pi)$ is the unique root of $k_1 \cot k_1 = -c/2$ (with $k_1 = \pi/2$ at $c = 0$).
2. **Neumann:** $\lambda_2(0, c) = \pi^2/4$ with odd eigenfunction $\sin(\pi x / 2)$, and $\lambda_1(0, c) = k_1^2 \in [0, \pi^2/4)$ where $k_1 \in [0, \pi/2)$ is the unique root of $k_1 \tan k_1 = c/2$ (with $k_1 = 0$ at $c = 0$).

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.free
label: PROVED
-->

*Proof of Proposition \ref{prop:free}.* Since $q_{0,c} \ge 0$ for $c \ge 0$ and the Dirichlet Poincaré inequality gives $q_{0,c}[u] > 0$ for nonzero $u \in H_0^1$, every Dirichlet eigenvalue is strictly positive. Because $V \equiv 0$ and $c\delta(x)$ are invariant under $x \mapsto -x$, the eigenspaces decompose into even and odd functions. On $[0, 1]$, any even Dirichlet solution has the form $\sin(k(1 - x))$ with $k > 0$; the jump condition $2 u'(0^+) = c u(0)$ reads $-2 k \cos k = c \sin k$, i.e., $k \cot k = -c/2$. Since $\frac{d}{dk}(k \cot k) = (\sin k \cos k - k)/\sin^2 k < 0$ on $(0, \pi)$, $k \mapsto k \cot k$ decreases strictly on $(0, \pi/2)$ from $1$ down to $0$ (remaining positive there) and decreases strictly from $0$ to $-\infty$ on $[\pi/2, \pi)$. Thus the lowest even Dirichlet root satisfies $k_1 \in [\pi/2, \pi)$ (with $k_1 = \pi/2$ at $c = 0$), while the next even root lies in $[3\pi/2, 2\pi)$ (with equality $3\pi/2$ at $c = 0$, strictly exceeding $\pi$). Odd Dirichlet eigenfunctions vanish at $x = 0$ and satisfy $u(1) = 0$, giving $\sin(m\pi x)$ ($m \ge 1$) with lowest eigenvalue $\pi^2$. Because $k_1^2 < \pi^2$, we have $\lambda_1(0, c) = k_1^2$ and $\lambda_2(0, c) = \pi^2$.

Similarly, any even Neumann solution on $[0, 1]$ has the form $\cos(k(1 - x))$ ($k \ge 0$, constant $1$ at $k = c = 0$); the jump condition $2 u'(0^+) = c u(0)$ reads $2 k \sin k = c \cos k$, i.e., $k \tan k = c/2$. On $[0, \pi/2)$, $k \tan k$ increases strictly from $0$ to $+\infty$, yielding a unique root $k_1 \in [0, \pi/2)$, while the next even root lies in $[\pi, 3\pi/2)$ (with equality $\pi$ at $c = 0$, strictly exceeding $\pi/2$). Odd Neumann eigenfunctions vanish at $x = 0$ and satisfy $u'(1) = 0$, giving $\sin((m - \tfrac{1}{2})\pi x)$ ($m \ge 1$) with lowest eigenvalue $\pi^2/4$. Since $k_1^2 < \pi^2/4$, we obtain $\lambda_1(0, c) = k_1^2$ and $\lambda_2(0, c) = \pi^2/4$. $\square$

## Failure of log-concavity and relation to prior work {#sec.literature}

For smooth convex potentials without point interactions ($c = 0$), the fundamental gap inequality on bounded convex Euclidean domains was studied by Singer, Wong, Yau, and Yau [SWYY85] and Yu and Zhong [YZ86], and resolved cleanly in one dimension by Lavine [Lav94] for both Dirichlet and Neumann boundary conditions. Ashbaugh and Benguria [AB89] proved optimal gap bounds for symmetric single-well potentials in one dimension. Andrews and Clutterbuck [AC11] proved the fundamental gap conjecture in arbitrary dimension using a two-point modulus-of-concavity comparison that relies critically on the log-concavity of the first eigenfunction $u_1$ (namely $(\ln u_1)'' \le 0$). Extensions to one-dimensional Schrödinger operators with Robin boundary conditions at the interval endpoints were proved by Andrews, Clutterbuck, and Hauer [ACH20] and, for single-well potentials, by Ashbaugh and Kielty [AK20]. Spectral gap optimization on quantum graphs was studied by Ahrami, El Allali, Harrell, and Kennedy [AEHK24].

When a repulsive midpoint point interaction $c > 0$ is present, log-concavity of $u_1$ fails immediately at the interior point $x = 0$: since $u_1 > 0$ on $(-1, 1)$ and $u_1'(0^+) - u_1'(0^-) = c u_1(0) > 0$, the logarithmic derivative satisfies
$$\frac{u_1'(0^+)}{u_1(0)} - \frac{u_1'(0^-)}{u_1(0)} = c > 0,$$
giving a positive Dirac mass $+c \delta(x)$ in $(\ln u_1)''$. Thus the log-concavity framework of Andrews and Clutterbuck [AC11] cannot be applied across $x = 0$, and the endpoint Robin methods of Andrews, Clutterbuck, and Hauer [ACH20] and Ashbaugh and Kielty [AK20] govern boundary parameters at $x = \pm 1$ rather than an interior jump condition.

Our proof replaces log-concavity by three steps anchored at $c = 0$ on the regular comparison theorem of Lavine [Lav94]. First, folding an affine-tilted ground state across $x = 0$ shows $u(0) < p(0)$ by reflected Wronskians. Second, Hellmann-Feynman differentiation in the barrier strength $c$ (rather than the tilt $a$) isolates $v(0)^2 + p(0)^2 - u(0)^2 > 0$ (where $v$ denotes the normalized second eigenfunction of $H(ax, c)$), which integrates from $c = 0$ to yield strict affine minimality $g(a, c) > g(0, c)$. Third, a compact convex chord descent argument reduces general convex potentials to affine tilts and characterizes constant potentials as the exact minimizers. Searches of arXiv, OpenAlex, Crossref, Zenodo, GitHub, Hexagon, and the Lean Zulip archive conducted on 2026-12-30 (UTC) found no prior fundamental gap theorem for convex potentials with a repulsive midpoint point interaction.

# Spectral preliminaries {#sec.prelim}

Before proving the three steps, we record simplicity, nodal structure, and analytic dependence of the lowest two eigenvalues on $c$ and $V$.

```{=latex}
\begin{lemma}[Simplicity, positivity, and single interior node]\label{lem:simplicity}
```

Let $c \ge 0$ and $V \in C([-1, 1])$. For both Dirichlet and Neumann boundary conditions:

1. Every eigenvalue of $H(V, c)$ is simple.
2. The first eigenfunction $u_1$ may be chosen strictly positive on $(-1, 1)$ (and strictly positive on $[-1, 1]$ for Neumann boundary conditions).
3. The second eigenfunction $u_2$ has a unique zero $z_0 \in (-1, 1)$, and $u_2$ changes sign strictly across $z_0$. Moreover, for $V \equiv 0$, $u_2$ is odd and satisfies $u_2(0) = 0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.simplicity
label: PROVED
-->

*Proof of Lemma \ref{lem:simplicity}.* First, if $u$ is a real-valued eigenfunction of $H(V, c)$ at eigenvalue $\lambda$, then $|u| \in \mathcal{D}_*$ satisfies $q_{V,c}[|u|] = q_{V,c}[u] = \lambda \|u\|^2$ (since $|u(0)| = u(0)$ up to sign and $|(|u|)'| = |u'|$ almost everywhere). By the Rayleigh-Ritz characterization, $|u_1|$ is also a ground-state eigenfunction, so $|u_1| \in \mathrm{Dom}(H(V, c))$. If $|u_1|(x_0) = 0$ at some $x_0 \in (-1, 1) \setminus \{0\}$, then $|u_1|$ has a minimum at $x_0$, forcing $(|u_1|)'(x_0) = 0$ and hence $|u_1| \equiv 0$ on that half-interval by Cauchy uniqueness for $-y'' + V y = \lambda y$. By continuity at $x = 0$, $|u_1|(0) = 0$; since $|u_1| \ge 0$ everywhere, $(|u_1|)'(0^\pm)$ would vanish or have opposite sign, forcing $|u_1|'(0^+) - |u_1|'(0^-) = c |u_1|(0) = 0$ and thus $|u_1| \equiv 0$ on $[-1, 1]$, impossible. If $|u_1|(0) = 0$, then $|u_1|'(0^+) \ge 0$ and $|u_1|'(0^-) \le 0$ while $|u_1|'(0^+) - |u_1|'(0^-) = 0$, forcing $|u_1|'(0^+) = |u_1|'(0^-) = 0$ and again $|u_1| \equiv 0$. Hence $|u_1| > 0$ on $(-1, 1)$, and in the Neumann case $|u_1|(\pm 1) > 0$ as well since $u'(\pm 1) = 0$ with $u(\pm 1) = 0$ would force $u \equiv 0$. Because any two linearly independent eigenfunctions at $\lambda_1$ would admit a nontrivial linear combination vanishing at $0$, $\lambda_1$ is simple and $u_1$ may be chosen strictly positive on $(-1, 1)$.

Simplicity of every eigenvalue $\lambda$ follows similarly: at the endpoint $x = 1$, the Dirichlet condition $u(1) = 0$ or Neumann condition $u'(1) = 0$ leaves a one-dimensional space of solutions on $[0, 1]$ up to scalar multiples. By continuity at $x = 0$ and the jump relation (2), the Cauchy data $(u(0), u'(0^-))$ on $[-1, 0]$ are uniquely determined up to the same scalar factor, so $\dim \ker(H(V, c) - \lambda) \le 1$.

Finally, let $u_2$ be normalized and orthogonal to $u_1$. Since $u_1 > 0$ on $(-1, 1)$, $u_2$ must change sign at least once on $(-1, 1)$. Any interior zero $z_0 \in (-1, 1)$ of $u_2$ is a strict sign-change point: if $z_0 \neq 0$ and $u_2'(z_0) = 0$, Cauchy uniqueness forces $u_2 \equiv 0$ on that half-interval and across $0$; if $z_0 = 0$ without sign change, then $u_2'(0^+) - u_2'(0^-) = c u_2(0) = 0$ together with opposite or vanishing signs forces $u_2'(0^+) = u_2'(0^-) = 0$ and again $u_2 \equiv 0$. Similarly, a Neumann endpoint zero $u_2(\pm 1) = 0$ with $u_2'(\pm 1) = 0$ would force $u_2 \equiv 0$. Suppose $u_2$ vanished at two distinct interior points $y_1 < y_2$ in $(-1, 1)$. Then the restrictions of $u_2$ to $(-1, y_1)$, $(y_1, y_2)$, and $(y_2, 1)$ (extended by zero outside each subinterval) give three nonzero linearly independent functions $w_1, w_2, w_3 \in \mathcal{D}_*$ whose supports intersect at most at isolated points, with $q_{V,c}$ diagonal on their span: if $0 \in (y_1, y_2)$, the midpoint term $c |w(0)|^2$ sits entirely inside the middle subinterval $(y_1, y_2)$, and if $y_1 = 0$ or $y_2 = 0$ the boundary contribution $c|w(0)|^2$ vanishes identically. Testing the weak eigenvalue equation against each cutoff $w_j$ yields $q_{V,c}[w_j] = \lambda_2 \|w_j\|^2$ and $q_{V,c}(w_j, w_k) = 0$ for $j \neq k$, creating a three-dimensional subspace on which $q_{V,c} \le \lambda_2$, contradicting $\lambda_2 < \lambda_3$. Hence $u_2$ has a unique zero $z_0 \in (-1, 1)$ and changes sign strictly across $z_0$. When $V \equiv 0$, parity symmetry and simplicity force $u_2$ to be either even or odd; an even second mode with $u_2(0) = 0$ would satisfy $u_2'(0^+) = -u_2'(0^-)$ and $u_2'(0^+) - u_2'(0^-) = 0$, forcing $u_2 \equiv 0$, while an even mode with $u_2(0) \neq 0$ would have symmetric zeros, impossible for a unique zero. Thus $u_2$ is odd and satisfies $u_2(0) = 0$. $\square$

Next we justify differentiating eigenvalues with respect to the barrier strength $c$ and bounded perturbations of $V$.

```{=latex}
\begin{lemma}[Hellmann-Feynman identities and Lipschitz continuity]\label{lem:hellmann}
```

Fix $V_0, W \in C([-1, 1])$ and either Dirichlet or Neumann boundary conditions.

1. For every $c_0 \ge 0$ and $j \in \{1, 2\}$, $c \mapsto \lambda_j(V_0, c)$ is real-analytic in a neighborhood of $c_0$ and satisfies
$$\partial_c \lambda_j(V_0, c) = u_j(0)^2, \tag{5}$$
where $u_j$ is the $L^2(-1, 1)$-normalized $j$-th eigenfunction of $H(V_0, c)$.
2. For every $c \ge 0$ and $j \in \{1, 2\}$, $t \mapsto \lambda_j(V_0 + t W, c)$ is real-analytic near $t = 0$ and satisfies
$$\left.\frac{d}{dt}\right|_{t=0} \lambda_j(V_0 + t W, c) = \int_{-1}^1 W(x)\,u_j(x)^2\,dx. \tag{6}$$
3. For all $V_1, V_2 \in C([-1, 1])$ and $c \ge 0$, $|\lambda_j(V_1, c) - \lambda_j(V_2, c)| \le \|V_1 - V_2\|_\infty$, and therefore
$$|G(V_1, c) - G(V_2, c)| \le 2\,\|V_1 - V_2\|_\infty. \tag{7}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.hellmann
label: PROVED
-->

*Proof of Lemma \ref{lem:hellmann}.* Because the form domain $\mathcal{D}_*$ is independent of $c$ and $V$, and $|u(0)|^2 \le \varepsilon \|u'\|^2 + C_\varepsilon \|u\|^2$ for every $\varepsilon > 0$ while $|\int_{-1}^1 W |u|^2| \le \|W\|_\infty \|u\|^2$, both $c \mapsto q_{V_0, c}$ (on $\mathbb{C}$ near $c_0 \ge 0$) and $t \mapsto q_{V_0 + t W, c}$ are holomorphic families of forms of type (a), whose associated operators $H$ form holomorphic families of type (B) in the sense of Kato [Kat95]. Adding a sufficiently large coercive shift $M_0 > 0$ makes $q + M_0 \|\cdot\|_{L^2}^2$ equivalent to the $\mathcal{D}_*$ norm, so the induced bounded map $\mathcal{D}_* \to \mathcal{D}_*^*$ is invertible and analytic near the parameter; by the Riesz resolvent contour around the simple eigenvalue $\lambda_j$ (Lemma \ref{lem:simplicity}), the eigenprojection $P_j$ varies analytically in $\mathcal{B}(L^2, \mathcal{D}_*)$. Normalizing a real-valued projected section $u_j$ along the real parameter keeps $u_j$ differentiable in the $\mathcal{D}_*$ norm, so point evaluation $u_j(0)$ is differentiable and the derivative terms cancel via the weak eigenvalue equation $q(u_j, \dot{u}_j) = \lambda_j (u_j, \dot{u}_j)_{L^2}$ and $\frac{d}{d\theta}\|u_j\|^2 = 0$. Differentiating $\lambda_j = q[u_j]$ therefore yields (5) and (6), including at $c_0 = 0$. Finally, since $|q_{V_1, c}[u] - q_{V_2, c}[u]| \le \|V_1 - V_2\|_\infty \|u\|^2$, the Courant-Fischer min-max principle gives $\lambda_j(V_1, c) - \|V_1 - V_2\|_\infty \le \lambda_j(V_2, c) \le \lambda_j(V_1, c) + \|V_1 - V_2\|_\infty$, from which (7) follows immediately. $\square$

# Step 1: Reflected midpoint trace comparison {#sec.step1}

Fix $c \ge 0$ and $a > 0$. Write $u$ for the $L^2(-1, 1)$-normalized positive ground state of $H(a x, c)$ with eigenvalue $E := \lambda_1(a x, c)$, and write $p$ for the $L^2(-1, 1)$-normalized positive ground state of $H(0, c)$ with eigenvalue $F := \lambda_1(0, c)$. By reflection parity of $H(0, c)$ and simplicity of $F$, $p(-x) = p(x)$ on $[-1, 1]$. On the half-interval $[0, 1]$, define
$$l(x) := u(-x), \qquad r(x) := u(x), \qquad s(x) := \frac{l(x) + r(x)}{2}, \qquad d(x) := \frac{l(x) - r(x)}{2}. \tag{8}$$
Observe that $s(0) = u(0)$, $d(0) = 0$, $l'' = (-a x - E) l$ and $r'' = (a x - E) r$ on $(0, 1)$, and
$$s'(0^+) = \frac{l'(0^+) + r'(0^+)}{2} = \frac{-u'(0^-) + u'(0^+)}{2} = \frac{c}{2}\,u(0) = \frac{c}{2}\,s(0), \tag{9}$$
while similarly $p'(0^+) = \frac{c}{2}\,p(0)$.
We first prove the general analytical mechanisms behind Step 1 as real-variable lemmas (whose non-strict core inequalities are formalized in Lean 4; to apply two-sided differentiability at $x = 0$ in Lemma \ref{lem:reflected}, extend each folded half-profile $l, r$ to $x < 0$ with a $C^1$ extension given by its right-hand tangent at $0$) and then apply them to $l, r, s, p$.

```{=latex}
\begin{lemma}[Reflected ratio monotonicity]\label{lem:reflected}
```

Let $l, r : \mathbb{R} \to \mathbb{R}$ be differentiable on $[0, 1)$ with $l(x) > 0$, $r(x) > 0$, and $l'(x) r(x) - l(x) r'(x) > 0$ for all $x \in [0, 1)$. Then $x \mapsto (l(x) - r(x)) / (l(x) + r(x))$ is strictly increasing on $[0, 1)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.reflected
label: PROVED
-->

*Proof of Lemma \ref{lem:reflected}.* On $[0, 1)$, $l(x) + r(x) > 0$ and the quotient rule yields
$$\frac{d}{dx}\left(\frac{l(x) - r(x)}{l(x) + r(x)}\right) = \frac{2\big(l'(x) r(x) - l(x) r'(x)\big)}{(l(x) + r(x))^2} > 0,$$
so the quotient is strictly increasing on $[0, 1)$. $\square$

```{=latex}
\begin{lemma}[Single-crossing flux positivity]\label{lem:flux}
```

Let $Z \in C([0, 1])$ satisfy $Z(0) = Z(1) = 0$ and be differentiable on $(0, 1)$ with $Z'(x) = h(x) w(x)$, where $w(x) > 0$ on $(0, 1)$ and $h : (0, 1) \to \mathbb{R}$ is strictly decreasing. Then $Z(x) \ge 0$ for all $x \in [0, 1]$ (and in fact $Z(x) > 0$ for all $x \in (0, 1)$).

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.flux
label: PROVED
-->

*Proof of Lemma \ref{lem:flux}.* Fix $x \in (0, 1)$. If $h(x) \ge 0$, then for every $t \in (0, x)$ we have $h(t) > h(x) \ge 0$ by strict decrease of $h$, so $Z'(t) = h(t) w(t) > 0$; by the mean value theorem on $[0, x]$, $Z(x) = Z(x) - Z(0) > 0$. If $h(x) < 0$, then for every $t \in (x, 1)$ we have $h(t) < h(x) < 0$, so $Z'(t) = h(t) w(t) < 0$; by the mean value theorem on $[x, 1]$, $-Z(x) = Z(1) - Z(x) < 0$, hence $Z(x) > 0$. $\square$

```{=latex}
\begin{lemma}[Midpoint trace comparison]\label{lem:trace_le}
```

Let $s, p \in C([0, 1])$ with $s \ge 0$ on $[0, 1]$, $p > 0$ on $[0, 1)$, $p \ge 0$ on $[0, 1]$, and $s/p$ nondecreasing on $[0, 1)$. If $\int_0^1 s(x)^2\,dx \le \int_0^1 p(x)^2\,dx$, then $s(0) \le p(0)$. Moreover, if $\int_0^1 s(x)^2\,dx < \int_0^1 p(x)^2\,dx$, then $s(0) < p(0)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.trace_le
label: PROVED
-->

*Proof of Lemma \ref{lem:trace_le}.* Since $p(0) > 0$ and $p$ is continuous on $[0, 1]$, we have $\int_0^1 p(x)^2\,dx > 0$. For every $x \in [0, 1)$, monotonicity of $s/p$ gives $s(0) / p(0) \le s(x) / p(x)$, hence $0 \le s(0) p(x) \le p(0) s(x)$. Passing to the limit $x \to 1^-$ by continuity extends this inequality to $x = 1$. Squaring gives $s(0)^2 p(x)^2 \le p(0)^2 s(x)^2$ on $[0, 1]$, and integrating yields
$$s(0)^2 \int_0^1 p(x)^2\,dx \le p(0)^2 \int_0^1 s(x)^2\,dx \le p(0)^2 \int_0^1 p(x)^2\,dx.$$
Dividing by $\int_0^1 p(x)^2\,dx > 0$ gives $s(0)^2 \le p(0)^2$, so $s(0) \le p(0)$ (with strict inequality whenever $\int_0^1 s^2 < \int_0^1 p^2$). $\square$

Applying Lemmas \ref{lem:reflected}, \ref{lem:flux}, and \ref{lem:trace_le} to $l, r, s, p$ yields the sharp midpoint trace inequality needed in Step 2.

```{=latex}
\begin{proposition}[Strict midpoint trace inequality for affine tilts]\label{prop:midpoint_trace}
```

For every $c \ge 0$ and $a > 0$, under either Dirichlet or Neumann boundary conditions, the normalized positive ground states $u$ of $H(ax, c)$ and $p$ of $H(0, c)$ satisfy
$$0 < u(0) < p(0). \tag{10}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.midpoint_trace
label: PROVED
-->

*Proof of Proposition \ref{prop:midpoint_trace}.* Define the reflected Wronskian $W(x) := l'(x) r(x) - l(x) r'(x)$ on $[0, 1]$. For $x \in (0, 1)$,
$$W'(x) = l''(x) r(x) - l(x) r''(x) = (-a x - E) l(x) r(x) - (a x - E) l(x) r(x) = -2 a x\,l(x) r(x) < 0,$$
because $a > 0$ and $l, r > 0$ on $(0, 1)$ by Lemma \ref{lem:simplicity}. At $x = 1$, $W(1) = 0$ in both the Dirichlet case ($l(1) = r(1) = 0$) and the Neumann case ($l'(1) = r'(1) = 0$). Hence $W(x) = -\int_x^1 W'(t)\,dt > 0$ for all $x \in [0, 1)$.

By Lemma \ref{lem:reflected}, $d(x)/s(x) = (l(x) - r(x))/(l(x) + r(x))$ is strictly increasing on $[0, 1)$, starting at $d(0)/s(0) = 0$. Therefore $d(x)/s(x) > 0$ on $(0, 1)$, and $d(x) > 0$ on $(0, 1)$.

Now consider the flux $Z(x) := s'(x) p(x) - s(x) p'(x)$ on $[0, 1]$. By (9),
$$Z(0^+) = s'(0^+) p(0) - s(0) p'(0^+) = \frac{c}{2} s(0) p(0) - \frac{c}{2} s(0) p(0) = 0,$$
and $Z(1) = 0$ in both the Dirichlet and Neumann cases. Differentiating on $(0, 1)$ using $s'' = -E s - a x d$ and $p'' = -F p$ yields
$$Z'(x) = s''(x) p(x) - s(x) p''(x) = \big(F - E - a x\,\frac{d(x)}{s(x)}\big)\,s(x) p(x).$$
Because $a > 0$ and $d/s > 0$ is strictly increasing on $(0, 1)$, the factor $h(x) := F - E - a x\,\frac{d(x)}{s(x)}$ is strictly decreasing on $(0, 1)$, while $w(x) := s(x) p(x) > 0$ on $(0, 1)$. Lemma \ref{lem:flux} therefore gives $Z(x) > 0$ for all $x \in (0, 1)$. Thus $(s/p)' = Z / p^2 > 0$ on $(0, 1)$, so $s/p$ is strictly increasing on $[0, 1)$ (in the Dirichlet case, $s(1) = p(1) = 0$ and $(s/p)(1^-)$ equals the finite derivative ratio $s'(1)/p'(1)$). Finally, because $d > 0$ on $(0, 1)$ and $u, p$ are $L^2(-1, 1)$-normalized,
$$2 \int_0^1 \big(s(x)^2 + d(x)^2\big)\,dx = \int_{-1}^1 u(x)^2\,dx = 1 = \int_{-1}^1 p(x)^2\,dx = 2 \int_0^1 p(x)^2\,dx,$$
which gives $\int_0^1 s(x)^2\,dx < \int_0^1 p(x)^2\,dx$. Lemma \ref{lem:trace_le} yields $u(0) = s(0) < p(0)$. $\square$

Figure 1 illustrates Proposition \ref{prop:midpoint_trace} at $c = 4$ and $a = 8$ under Dirichlet boundary conditions, showing the inward midpoint cusp of $p(x)$ and $u(x)$, the strict inequality $u(0) < p(0)$, and the positive reflected Wronskians $W$ and $Z$ driving the increase of $s/p$.

![Left: normalized Dirichlet ground states at barrier strength $c = 4$ for the flat potential ($p$, solid blue) and an affine tilt $V(x) = 8x$ ($u$, dashed orange), showing the upward slope jump at $x = 0$ and $u(0) = 0.548 < p(0) = 0.683$. Right: on the half-interval from $0$ to $1$, the ratio $s(x)/p(x)$ increases strictly while the scaled Wronskians $W(x)$ and $Z(x)$ stay strictly positive inside $(0, 1)$.\label{fig:cusp}](figures/fig1_profiles_cusp.png){width=96%}

<!-- audio-description
Figure 1 shows two panels for Dirichlet boundary conditions at c = 4. Left: the symmetric flat ground state p(x) peaks away from zero and dips to an inward cusp at x = 0 with p(0) = 0.683, whereas the tilted ground state u(x) for V(x) = 8x shifts to the left with midpoint value u(0) = 0.548 marked by an arrow. Right: on [0, 1], s(x)/p(x) increases strictly from 0.802 at x = 0 above 1.0 near x = 0.8, while 1 + 0.15 W/W_max decreases from 1.15 to 1.0 and 1 + 0.15 Z/Z_max is arched strictly above 1.0 on (0, 1).
-->

This midpoint trace deficit supplies the positive integrand required to compare gaps by varying the barrier strength $c$.

# Step 2: Barrier-strength integration {#sec.step2}

With Proposition \ref{prop:midpoint_trace} in hand, we bypass differentiation in the tilt parameter $a$ and integrate instead with respect to the barrier strength $c$.

```{=latex}
\begin{lemma}[Barrier-strength integration]\label{lem:affine_int}
```

Let $c \ge 0$, and let $g_a, g_0, u_0, p_0, w_0 : \mathbb{R} \to \mathbb{R}$ satisfy $g_a(0) \ge g_0(0)$, continuity of $t \mapsto g_a(t) - g_0(t)$ on $[0, c]$, differentiability on $(0, c)$ with derivative
$$\frac{d}{dt}\big(g_a(t) - g_0(t)\big) = w_0(t)^2 + p_0(t)^2 - u_0(t)^2,$$
and $0 \le u_0(t) \le p_0(t)$ on $(0, c)$. Then $g_a(c) \ge g_0(c)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.affine_int
label: PROVED
-->

*Proof of Lemma \ref{lem:affine_int}.* On $(0, c)$, $0 \le u_0(t) \le p_0(t)$ gives $p_0(t)^2 - u_0(t)^2 \ge 0$, and hence $w_0(t)^2 + p_0(t)^2 - u_0(t)^2 \ge 0$. By the mean value theorem, $t \mapsto g_a(t) - g_0(t)$ is nondecreasing on $[0, c]$, so $g_a(c) - g_0(c) \ge g_a(0) - g_0(0) \ge 0$. $\square$

```{=latex}
\begin{proposition}[Strict affine gap comparison]\label{prop:affine_gap}
```

For every $c \ge 0$ and every $a \in \mathbb{R} \setminus \{0\}$, under either Dirichlet or Neumann boundary conditions,
$$g(a, c) > g(0, c). \tag{11}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.affine_gap
label: PROVED
-->

*Proof of Proposition \ref{prop:affine_gap}.* By reflection $x \mapsto -x$, $g(-a, c) = g(a, c)$, so it suffices to assume $a > 0$. At $c = 0$, the regular fundamental gap theorem of Lavine [Lav94] gives $g(a, 0) > g(0, 0)$ for all $a \neq 0$ under both Dirichlet and Neumann boundary conditions (see also Andrews, Clutterbuck, and Hauer [ACH20], Theorems 1.3 and 1.4, which discuss the Dirichlet and Neumann cases while attributing them to Lavine).

For $t \ge 0$, write $u(\cdot; t)$ and $v(\cdot; t)$ for the normalized first and second eigenfunctions of $H(ax, t)$, and $p(\cdot; t)$ and $v_0(\cdot; t)$ for those of $H(0, t)$. By Lemma \ref{lem:simplicity}, $v_0(0; t) = 0$ for all $t \ge 0$. Applying (5) of Lemma \ref{lem:hellmann} to $\lambda_2$ and $\lambda_1$ at $ax$ and at $0$ cancels $v_0(0; t)^2 = 0$ and gives, for every $t \ge 0$,
$$\partial_t\big[g(a, t) - g(0, t)\big] = v(0; t)^2 + p(0; t)^2 - u(0; t)^2. \tag{12}$$
By Proposition \ref{prop:midpoint_trace}, $0 < u(0; t) < p(0; t)$ for every $t \ge 0$, so the right-hand side of (12) is strictly positive everywhere on $[0, \infty)$. Applying Lemma \ref{lem:affine_int} with $w_0(t) = v(0; t)$ (or integrating (12) from $0$ to $c$) yields $g(a, c) - g(0, c) \ge g(a, 0) - g(0, 0) > 0$. $\square$

```{=latex}
\begin{remark}[Why differentiation in $c$ succeeds where differentiation in $a$ stalls]\label{rem:tilt_bypass}
```

Multiplying $-u'' + (a x - E) u = 0$ by $2 u'$ off $x = 0$ yields $(u'^2 + (E - a x) u^2)' = -a u^2$ on $(-1, 0) \cup (0, 1)$, but at $x = 0$ the energy function $H(x) := u'(x)^2 + (E - a x) u(x)^2$ suffers the jump $H(0^+) - H(0^-) = c\,u(0)\big(u'(0^+) + u'(0^-)\big)$. Subtracting the identities for the second and first modes at $a \neq 0$ leaves an uncontrolled combination of endpoint traces and midpoint derivatives, yielding no definite sign for $\partial_a g(a, c)$. Integrating (12) with respect to $c$ eliminates endpoint traces completely and converts the problem into the midpoint trace order $u(0) < p(0)$.

```{=latex}
\end{remark}
```

Figure 2 displays the affine gap curves $g(a, c)$ across $c \in [0, 16]$ for $a \in \{0, 2, 8, 15\}$ under both boundary conditions, confirming that for every nonzero tilt, $g(a, c)$ lies strictly above $g(0, c)$ throughout.

![Affine fundamental gaps $g(a, c)$ as functions of the repulsive barrier strength $c \in [0, 16]$ for $a = 0$ (solid black), $a = 2$ (solid blue), $a = 8$ (dashed orange), and $a = 15$ (dash-dotted green), under Dirichlet (left) and Neumann (right) boundary conditions. Every nonzero tilt curve stays strictly above the flat reference curve $g(0, c)$.\label{fig:hf}](figures/fig2_hellmann_feynman.png){width=96%}

<!-- audio-description
Figure 2 shows two side-by-side line plots of the affine gap g(a, c) against c from 0 to 16 for Dirichlet (left) and Neumann (right) boundary conditions. In both panels, the flat curve a = 0 (solid black) decreases monotonically and forms the strict lower envelope beneath a = 2 (solid blue), a = 8 (dashed orange), and a = 15 (dash-dotted green).
-->

It remains to lift this strict affine inequality to arbitrary continuous convex potentials without differentiating in the tilt parameter.

# Step 3: Compact two-moment convex chord descent {#sec.step3}

To lift Proposition \ref{prop:affine_gap} from affine potentials to arbitrary continuous convex potentials $V \in C([-1, 1])$, we use a two-moment compact descent argument over a triangle of convex combinations.

```{=latex}
\begin{lemma}[Convex chord descent]\label{lem:chord_descent}
```

Let $M \ge 0$, $\varepsilon > 0$, $-1 \le x_1 < x_2 \le 1$, and let $V \in C([-1, 1])$ be convex and $M$-Lipschitz on $[-1, 1]$. Set $m := (V(x_2) - V(x_1))/(x_2 - x_1)$ and $q := V(x_1) - m x_1$. Suppose $f \in L^1(-1, 1)$ is an integrable representative on $[-1, 1]$ satisfying $f(x) \ge 0$ for $x \in [-1, x_1) \cup (x_2, 1]$ and $f(x) \le 0$ for $x \in [x_1, x_2]$. Then:

1. $|m| \le M$,
2. $\big(V(x) - (m x + q)\big)\,f(x) \ge 0$ for every $x \in [-1, 1]$, and
3. $-\int_{-1}^1 \big(V(x) - (m x + q)\big)\,f(x)\,dx - \varepsilon < 0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.chord_descent
label: PROVED
-->

*Proof of Lemma \ref{lem:chord_descent}.* The slope bound $|m| = |V(x_2) - V(x_1)|/(x_2 - x_1) \le M$ is immediate from the $M$-Lipschitz assumption. By convexity of $V$ on $[-1, 1]$, the secant line $m x + q$ lies above $V(x)$ on $[x_1, x_2]$ (where $f(x) \le 0$) and below $V(x)$ on $[-1, x_1) \cup (x_2, 1]$ (where $f(x) \ge 0$). Thus $\big(V(x) - (m x + q)\big)\,f(x) \ge 0$ pointwise on $[-1, 1]$, so its integral is nonnegative, and subtracting $\varepsilon > 0$ gives a strictly negative value. $\square$

The next lemma verifies that the eigenfunction square difference $f = u_2^2 - u_1^2$ satisfies the sign pattern required by Lemma \ref{lem:chord_descent} even when $c > 0$.

```{=latex}
\begin{lemma}[Sign pattern of $u_2^2 - u_1^2$ across the point interaction]\label{lem:sign_pattern}
```

Let $c \ge 0$ and $V \in C([-1, 1])$, and let $u_1, u_2$ be normalized eigenfunctions of $H(V, c)$ with $u_1 > 0$ on $(-1, 1)$. Then $u_2 / u_1$ is strictly monotone on $(-1, 1)$. Consequently, $f := u_2^2 - u_1^2$ has zero mean $\int_{-1}^1 f(x)\,dx = 0$ and there exist $-1 \le x_1 < x_2 \le 1$ such that $f \ge 0$ on $[-1, x_1) \cup (x_2, 1]$, $f \le 0$ on $[x_1, x_2]$, and $f(x) \neq 0$ for all $x \in (-1, 1) \setminus \{x_1, x_2\}$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.sign_pattern
label: PROVED
-->

*Proof of Lemma \ref{lem:sign_pattern}.* By Lemma \ref{lem:simplicity}, $u_2$ has a unique interior zero $z_0 \in (-1, 1)$ and changes sign strictly across $z_0$; replacing $u_2$ by $-u_2$ if necessary, assume $u_2 > 0$ on $(-1, z_0)$ and $u_2 < 0$ on $(z_0, 1)$. Consider the Wronskian $W_{12}(x) := u_1(x) u_2'(x) - u_1'(x) u_2(x)$ on $(-1, 0) \cup (0, 1)$. At $x = 0$, the jump relation (2) gives
$$W_{12}(0^+) - W_{12}(0^-) = u_1(0)\big(u_2'(0^+) - u_2'(0^-)\big) - u_2(0)\big(u_1'(0^+) - u_1'(0^-)\big) = u_1(0) c u_2(0) - u_2(0) c u_1(0) = 0,$$
so $W_{12}$ extends continuously across $x = 0$ and also satisfies $W_{12}(\pm 1) = 0$ under both Dirichlet and Neumann boundary conditions. Off $x = 0$,
$$W_{12}'(x) = u_1(x) u_2''(x) - u_1''(x) u_2(x) = -G(V, c)\,u_1(x) u_2(x).$$
Because $G(V, c) > 0$ and $u_1 > 0$, $W_{12}'(x) < 0$ on $(-1, z_0) \setminus \{0\}$ and $W_{12}'(x) > 0$ on $(z_0, 1) \setminus \{0\}$. Together with $W_{12}(-1) = W_{12}(1) = 0$ and continuity at $x = 0$, this forces $W_{12}(x) < 0$ everywhere on $(-1, 1)$. Therefore $(u_2 / u_1)' = W_{12} / u_1^2 < 0$ on $(-1, 1) \setminus \{0\}$, and since $u_2 / u_1$ is continuous at $x = 0$, $u_2 / u_1$ is strictly decreasing on all of $(-1, 1)$.

Since $u_2 / u_1$ decreases strictly from $(u_2 / u_1)(-1^+) > 0$ (equal to the finite derivative ratio $u_2'(-1)/u_1'(-1)$ in the Dirichlet case, since $u_1'(-1) > 0$) through $0$ at $z_0$ to $(u_2 / u_1)(1^-) < 0$ (equal to $u_2'(1)/u_1'(1)$ in the Dirichlet case, since $u_1'(1) < 0$), the set $\{x \in (-1, 1) : |u_2(x)/u_1(x)| < 1\}$ is a nonempty open interval $(x_1, x_2)$ containing $z_0$, with $-1 \le x_1 < z_0 < x_2 \le 1$ (if $u_2 / u_1 \le 1$ near $-1$, set $x_1 = -1$; if $u_2 / u_1 \ge -1$ near $1$, set $x_2 = 1$). Then $f = u_1^2 ((u_2/u_1)^2 - 1)$ vanishes on $(-1, 1)$ at most at $\{x_1, x_2\} \cap (-1, 1)$ (while also vanishing at $\pm 1$ in the Dirichlet case), satisfies $f \ge 0$ on $[-1, x_1) \cup (x_2, 1]$ and $f \le 0$ on $[x_1, x_2]$, and obeys $\int_{-1}^1 f = \|u_2\|^2 - \|u_1\|^2 = 0$. $\square$

We now complete the proof of Theorem \ref{thm:main}.

*Proof of Theorem \ref{thm:main}.* Assume first that $V \in C([-1, 1])$ is convex and $M$-Lipschitz for some $M \ge 0$. Fix $\varepsilon > 0$ and consider the compact triangle
$$T_M := \{(t, b) \in \mathbb{R}^2 : 0 \le t \le 1,\ |b| \le M(1 - t)\}.$$
For every $(t, b) \in T_M$, the potential $t V(x) + b x$ is convex on $[-1, 1]$. By (7) of Lemma \ref{lem:hellmann}, $(t, b) \mapsto \Phi_\varepsilon(t, b) := G(t V + b x, c) + \varepsilon t$ is continuous on the compact set $T_M$, so it attains a global minimum at some $(t_*, b_*) \in T_M$.

Suppose for contradiction that $t_* > 0$. Let $u_1, u_2$ be normalized eigenfunctions of $H(t_* V + b_* x, c)$, set $f := u_2^2 - u_1^2$, and choose $-1 \le x_1 < x_2 \le 1$ from Lemma \ref{lem:sign_pattern}. Let $m := (V(x_2) - V(x_1))/(x_2 - x_1)$ and $q := V(x_1) - m x_1$. For any $h \in (0, t_*)$, define $t(h) := t_* - h \in (0, 1)$ and $b(h) := b_* + h m$. By Lemma \ref{lem:chord_descent}, $|m| \le M$, so
$$|b(h)| \le |b_*| + h |m| \le M(1 - t_*) + h M = M(1 - t(h)),$$
meaning $(t(h), b(h)) \in T_M$ for all $h \in (0, t_*)$. Along this line segment, the potential changes by
$$(t(h) V(x) + b(h) x) - (t_* V(x) + b_* x) = -h\,\big(V(x) - m x\big),$$
and adding the constant $h q$ leaves the eigenvalue gap $G$ unchanged. By (6) of Lemma \ref{lem:hellmann} and Lemma \ref{lem:chord_descent}, the right-hand derivative of $\Phi_\varepsilon(t(h), b(h))$ at $h = 0^+$ equals
$$\left.\frac{d}{dh}\right|_{h=0^+} \Phi_\varepsilon(t(h), b(h)) = -\int_{-1}^1 \big(V(x) - (m x + q)\big)\,f(x)\,dx - \varepsilon \le -\varepsilon < 0,$$
contradicting minimality of $(t_*, b_*)$. Hence $t_* = 0$, so $(1, 0) \in T_M$ gives
$$G(V, c) + \varepsilon = \Phi_\varepsilon(1, 0) \ge \Phi_\varepsilon(0, b_*) = g(b_*, c) \ge g(0, c)$$
by Proposition \ref{prop:affine_gap}. Letting $\varepsilon \to 0^+$ establishes $G(V, c) \ge g(0, c)$ for all Lipschitz convex potentials.

For an arbitrary continuous convex potential $V \in C([-1, 1])$, let $V_n$ ($n \ge 1$) be the piecewise-linear convex interpolant of $V$ on the uniform grid $\{-1 + 2k/n : 0 \le k \le n\}$. Each $V_n$ is convex and Lipschitz on $[-1, 1]$, and uniform continuity of $V$ on $[-1, 1]$ implies $\|V_n - V\|_\infty \to 0$ as $n \to \infty$. Passing to the limit via (7) gives $G(V, c) = \lim_{n \to \infty} G(V_n, c) \ge g(0, c) = G(0, c)$.

Finally, suppose $V \in C([-1, 1])$ is convex and achieves equality $G(V, c) = G(0, c)$. Let $u_1, u_2$ be normalized eigenfunctions of $H(V, c)$, let $f = u_2^2 - u_1^2$, and let $-1 \le x_1 < x_2 \le 1$ be given by Lemma \ref{lem:sign_pattern}. Let $m_0 x + q_0$ be the affine chord of $V$ through $(x_1, V(x_1))$ and $(x_2, V(x_2))$. For every $s \in [0, 1]$, the potential $V_s := (1 - s) V + s(m_0 x + q_0)$ is continuous and convex on $[-1, 1]$, so the inequality already proved yields $G(V_s, c) \ge G(0, c) = G(V, c)$. Consequently, by (6) of Lemma \ref{lem:hellmann},
$$0 \le \left.\frac{d}{ds}\right|_{s=0^+} G(V_s, c) = -\int_{-1}^1 \big(V(x) - (m_0 x + q_0)\big)\,f(x)\,dx.$$
On the other hand, convexity of $V$ and the sign pattern of $f$ give $\big(V(x) - (m_0 x + q_0)\big)\,f(x) \ge 0$ everywhere on $[-1, 1]$. Thus the integral vanishes identically. Because the integrand is continuous and nonnegative while $f(x) \neq 0$ for all $x \in (-1, 1) \setminus \{x_1, x_2\}$, we obtain $V(x) = m_0 x + q_0$ on $[-1, 1]$. Then $g(m_0, c) = G(V, c) = g(0, c)$, which forces $m_0 = 0$ by Proposition \ref{prop:affine_gap}. Therefore $V \equiv q_0$ is constant on $[-1, 1]$. $\square$

# Contrast with the attractive regime {#sec.attractive}

Theorem \ref{thm:main} depends essentially on the repulsive sign $c \ge 0$. Lemmas \ref{lem:simplicity} and \ref{lem:hellmann} and Proposition \ref{prop:midpoint_trace} extend verbatim to all $c \in \mathbb{R}$ because their proofs never use $c \ge 0$. Hence for any fixed $a \neq 0$, the barrier-strength derivative (12) still satisfies $\partial_c [g(a, c) - g(0, c)] = v(0; c)^2 + p(0; c)^2 - u(0; c)^2 > 0$ for all $c \in \mathbb{R}$, so $c \mapsto g(a, c) - g(0, c)$ increases strictly across all $c \in \mathbb{R}$. In the attractive regime $c = -\gamma < 0$, integrating backward from $0$ to $-\gamma$ subtracts a positive quantity, and if $g(a, -\gamma_0) < g(0, -\gamma_0)$ at one attractive coupling $-\gamma_0$, the same reversal persists for every stronger attraction $\gamma \ge \gamma_0$. Exact rational Taylor-series brackets show that this reversal indeed occurs at explicit attractive test couplings.

```{=latex}
\begin{remark}[Failure for strong attractive interactions]\label{rem:attractive}
```

For $c = -\gamma < 0$, consider the affine tilt $a = 0.01$ and the exact rational Taylor expansion of degree $100$ around $x = 0$ on $[0, 1]$ and $[-1, 0]$. On $[0, 1]$, let $\phi_1^\pm, \phi_2^\pm$ solve $-y'' + (\pm a x - \lambda) y = 0$ with initial data $(\phi_1^\pm(0), (\phi_1^\pm)'(0)) = (1, 0)$ and $(\phi_2^\pm(0), (\phi_2^\pm)'(0)) = (0, 1)$, and set $(U, V) = (\phi_1^+(1), \phi_2^+(1))$ (Dirichlet) or $((\phi_1^+)'(1), (\phi_2^+)'(1))$ (Neumann), and $(W, T)$ similarly from $\phi_1^-, \phi_2^-$. Writing the folded half-profiles as $r = q \phi_1^+ + b \phi_2^+$ and $l = q \phi_1^- + d \phi_2^-$ in the unknowns $q := \psi(0)$, $b := r'(0^+)$, and $d := l'(0^+)$, the endpoint conditions and the jump $r'(0^+) + l'(0^+) = -\gamma \psi(0)$ form the homogeneous linear system $U q + V b = 0$, $W q + T d = 0$, $\gamma q + b + d = 0$, whose determinant is $-(U T + W V - \gamma V T)$. By uniqueness for the initial value problem, a nontrivial matched eigenfunction exists (including $q = 0$ at $a = 0$ where $V = T = 0$) if and only if $U T + W V - \gamma V T = 0$. For $|\lambda| < 10$, $|a| \le 0.01$, and $0 \le \gamma \le 3$, the first-order system for $(y, y'/4)$ on the disk $|z| \le 6$ has $\ell^\infty$ matrix norm at most $4$, so Cauchy's coefficient bound gives $|b_n| \le e^{24}/6^n$, leaving Taylor remainder below $10^{-65}$ in $U, V, W, T$ and below $9 \times 10^{-55} < 10^{-52}$ in $UT + WV - \gamma VT$. For $i \in \{0, 1, 2, 3\}$ indexing $(\lambda_1(0, -\gamma), \lambda_2(0, -\gamma), \lambda_1(a, -\gamma), \lambda_2(a, -\gamma))$ in order, testing the exact rational brackets $[J_i / 10^{17}, (J_i + 1)/10^{17}]$ with $J = [-44266085473429042, 986960440108935861, -44266177930289371, 986960347651941518]$ at $\gamma = 2.28675$ (Dirichlet) and $J = [-245307431239793245, 246740110027233965, -245307810859376356, 246739730396493945]$ at $\gamma = 2.87066$ (Neumann) yields $(-1)^{i+e}(UT + WV - \gamma VT) > 10^{-19}$ at all $16$ rational endpoints $(J_i + e)/10^{17}$ ($e \in \{0, 1\}$), enclosing one root per bracket. Moreover, at $a = 0$, the third eigenvalue solves $k \cot k = \gamma/2$ on $(\pi, 3\pi/2)$ (Dirichlet) or $k \tan k = -\gamma/2$ on $(\pi/2, \pi)$ (Neumann); checking the left endpoint plus $0.1$ gives $\lambda_3(0, -\gamma) > (\pi + 0.1)^2$ (Dirichlet) or $(\pi/2 + 0.1)^2$ (Neumann), so min-max perturbation under $|a| = 0.01$ keeps $\lambda_3(a, -\gamma)$ strictly above all four brackets and identifies the bracketed roots as $\lambda_1$ and $\lambda_2$. Consequently, $g(0.01, -2.28675) - g(0, -2.28675) \le -134012 / 10^{17} < 0$ (Dirichlet) and $g(0.01, -2.87066) - g(0, -2.87066) \le -11156907 / 10^{17} < 0$ (Neumann). By monotonicity in $c$, the same $a = 0.01$ reversal persists for all $\gamma \ge 2.28675$ (Dirichlet) and $\gamma \ge 2.87066$ (Neumann). Solving the $a = 10^{-8}$ finite-difference curvature proxy $(g(a, -\gamma) - g(0, -\gamma))/a^2 = 0$ in 45-digit arithmetic places the local curvature roots near $\gamma_D \approx 2.28674838727$ and $\gamma_N \approx 2.87064344279$.

```{=latex}
\end{remark}
```

Figure 3 contrasts the repulsive gap ratios $G(V, c)/g(0, c) > 1$ for four representative non-affine convex potentials across $c \in [0, 50]$ with the negative shift $g(a, -\gamma) - g(0, -\gamma) < 0$ at these two attractive test couplings.

![Left: fundamental gap ratio $G(V, c)/g(0, c)$ for non-affine convex potentials $5x^2$, $10|x - 0.3|$, $5e^x$, and $20(x + 0.2)_+$ across $c \in [0, 50]$ under Dirichlet (solid) and Neumann (dashed) boundary conditions, all strictly above $1$. Right: scaled gap shift $g(a, -\gamma) - g(0, -\gamma)$ against linear tilt $a \in [0, 0.025]$ in the attractive regime at $\gamma = 2.28675$ (Dirichlet, $\times 10^{12}$, solid blue) and $\gamma = 2.87066$ (Neumann, $\times 10^{10}$, dashed orange), with markers at $a = 0.01$.\label{fig:convex_gaps}](figures/fig3_convex_gaps.png){width=96%}

<!-- audio-description
Figure 3 has two panels. Left: log-scale plot of G(V, c)/g(0, c) from c = 0 to 50 for four non-affine convex potentials in Dirichlet (solid) and Neumann (dashed) boundary conditions; every curve stays strictly above the horizontal dotted line at 1.0, rising up to nearly 100 for 20(x+0.2)_+ in the Neumann case. Right: scaled gap shift g(a, -gamma) - g(0, -gamma) against tilt a from 0 to 0.025, dipping strictly below the zero line for both Dirichlet (gamma = 2.28675, circle at a = 0.01) and Neumann (gamma = 2.87066, square at a = 0.01).
-->

These exact rational tests show that sufficiently strong attractive coupling defeats the comparison, while for any fixed nonzero tilt continuity at $c = 0$ preserves positivity for sufficiently small attraction.

# Scope, formal verification, and numerical checks {#sec.checks}

## Scope {#sec.scope}

Theorem \ref{thm:main} and Corollary \ref{cor:interval} cover one-dimensional Schrödinger operators $-\frac{d^2}{dx^2} + c\delta(x - x_0) + V(x)$ on any bounded interval with a single repulsive point interaction $c \ge 0$ at the exact midpoint $x_0$, Dirichlet or Neumann boundary conditions, and continuous convex $V$. Higher-dimensional domains, off-center point interactions, attractive couplings $c < 0$, non-convex potentials, and multi-point interactions lie outside the scope of Theorem \ref{thm:main} and Corollary \ref{cor:interval}.

## Lean 4 verification {#sec.lean}

The accompanying Lean 4 formalization built on Mathlib v4.36.0 proves the five core real-variable statements (reflected ratio monotonicity for Lemma \ref{lem:reflected}, the weak $Z \ge 0$ core of Lemma \ref{lem:flux}, the weak $s(0) \le p(0)$ core of Lemma \ref{lem:trace_le}, barrier-strength integration for Lemma \ref{lem:affine_int}, and convex chord descent for Lemma \ref{lem:chord_descent}) with zero `sorry` placeholders and exclusively the standard axioms `propext`, `Classical.choice`, and `Quot.sound`.

The trust boundary is explicit: the operator-theoretic preliminaries (Lemmas \ref{lem:simplicity} and \ref{lem:hellmann}), the folded tangent extension at $x = 0$, the strict clauses of Lemmas \ref{lem:flux} and \ref{lem:trace_le} ($Z > 0$ on $(0, 1)$ and $s(0) < p(0)$ under $\int_0^1 s^2 < \int_0^1 p^2$) and their application to ODE eigenfunctions in Proposition \ref{prop:midpoint_trace}, and the Wronskian nodal argument of Lemma \ref{lem:sign_pattern} are proved in prose in Sections \ref{sec.prelim} through \ref{sec.step3}, while the regular $c = 0$ theorem of Lavine [Lav94] is cited as an external input.

## Numerical and C99 checks {#sec.numerics}

Independent high-precision computations (45-digit working precision with 40-point Gauss-Legendre normalization and composite 8-point Gauss-Legendre quadrature over $[0, c]$, together with Richardson-extrapolated finite differences) and a standalone zero-libm C99 certifier verify the analytical identities and examples across both boundary conditions. Table \ref{tab:checks} summarizes the checks; they confirm finite-range instances and do not substitute for the proofs.

| Check | Range tested | Runs | Outcome |
|:--------------------------|:---------------------------------------|:------:|:--------------------------------------|
| Free spectrum vs Taylor det | $c \in \{0, 0.5, 2, 10, 50\}$, D and N | 10 | max error $7.0 \times 10^{-46}$ |
| Step 1 Wronskians and traces | $(a, c)$ in $\{(2, 0.5)$, $(2, 1.5)$, $(8, 4)$, $(15, 12)$, $(10, 50)\}$, D and N | 10 | $W, Z > 0$, $u(0) < p(0)$ |
| Step 2 Hellmann-Feynman rate | $(a, c)$ in $\{(2, 0.5)$, $(2, 1.5)$, $(8, 4)$, $(15, 12)$, $(10, 50)\}$, D and N | 10 | HF diff $\le 5.5 \times 10^{-25}$; quad $\le 4.0 \times 10^{-9}$ |
| Non-affine convex ratios | 6 potentials, $c \in \{0, 0.5, 2, 10, 50\}$ | 60 | ratio $\ge 1.1027$ |
| Zero-libm C99 brackets and traces | $c \in \{0.5, 1.5, 2, 4, 10, 50\}$, 3 mutants | 12 | `-O0 == -O2 == UBSan`, `FMA=0` |
| Attractive rational brackets | $a = 0.01$, $\gamma \in \{2.28675, 2.87066\}$ | 2 | tail $< 10^{-52}$, shift $\le -1.34 \times 10^{-12}$ |

: Summary of 45-digit Python, zero-libm C99, and exact rational verification runs across Dirichlet (D) and Neumann (N) boundary conditions.\label{tab:checks}

All verified finite-range checks agree with the theorem and remark within the stated working tolerances.

# Concluding remarks {#sec.conclusion}

Placing a repulsive point interaction $+c\delta(x)$ at the midpoint of a one-dimensional box breaks the log-concavity property of the ground state, yet the flat potential $V \equiv 0$ remains the minimizer of the fundamental gap among all continuous convex potentials for both Dirichlet and Neumann boundary conditions, with equality if and only if $V$ is constant.

The proof shows why: folding the tilted ground state across the midpoint converts the missing log-concavity into a monotone reflected quotient and a sharp midpoint trace ordering $u(0) < p(0)$, while differentiating and integrating with respect to the barrier strength $c$ bypasses uncontrollable endpoint energy traces and anchors the gap excess directly on the classical $c = 0$ theorem.

# Code and data {#sec.code}

This archive contains the Lean 4 project in `lean/` (formalization `MidpointDeltaGap.Core`, statement file `lean/Challenge.lean`, and theorems `reflected_ratio_order`, `single_crossing_flux`, `midpoint_trace_le`, `affine_gap_compare`, and `convex_chord_descent`, verified with `leanchecker`), the 45-digit `mpmath`/`numpy` Python verification suite (`code/verify_delta_gap.py`, including `verify_attractive_counterexample`) and figure script (`code/make_figures.py`), the zero-libm C99 certifier (`code/cert_delta_gap.c` and `code/verify_c99.sh`, built with `-std=c99`, `-Wall`, `-Wextra`, `-Werror`, `-ffp-contract=off`, `-mno-fma`, and `-fno-builtin`, and verified byte-identical across `-O0`, `-O2`, and `UBSan+ASan` on GCC 13.3 and GCC 15.2 with `FMA=0` and three rejected sabotage mutants), archived verification outputs in `results/`, figures in `figures/`, and a companion introduction in `intro/`. Run `make check` (or `make -B check`) for the 45-digit Python verifier, `make c99` for the C99 certifier, `make figures` to redraw the figures, and `make lean` to build and verify the Lean project.

The code and data are archived at https://github.com/mik-tf/schrodinger-midpoint-delta-fundamental-gap (DOI: 10.5281/zenodo.25822266).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Richard Lavine and to Ben Andrews, Julie Clutterbuck, and Daniel Hauer, whose one-dimensional fundamental gap comparisons in *The eigenvalue gap for one-dimensional convex potentials* [Lav94] and *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions* [ACH20] provide the zero-coupling anchor for our barrier-strength integration.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), 899-916, arXiv:1006.1686, doi:10.1090/S0894-0347-2011-00699-1.
- **[ACH20]** B. Andrews, J. Clutterbuck, D. Hauer, *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions*, Proc. Amer. Math. Soc. **149** (2021), no. 4, 1481-1493, doi:10.1090/proc/15140, arXiv:2002.06900.
- **[AEHK24]** M. Ahrami, Z. El Allali, E. M. Harrell, J. B. Kennedy, *Optimizing the fundamental eigenvalue gap of quantum graphs*, arXiv:2401.04344 (2024).
- **[AGHH05]** S. Albeverio, F. Gesztesy, R. Høegh-Krohn, H. Holden, *Solvable Models in Quantum Mechanics*, 2nd ed., AMS Chelsea Publishing, Providence, RI, 2005.
- **[AK20]** M. S. Ashbaugh, D. Kielty, *Spectral gaps of 1-D Robin Schrödinger operators with single-well potentials*, J. Math. Phys. **61** (2020), 091507, doi:10.1063/5.0015671, arXiv:2006.00308.
- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), 419-424, doi:10.1090/S0002-9939-1989-0942630-x.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, 2nd ed., Springer, Berlin, 1995.
- **[Lav94]** R. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), 815-821, doi:10.1090/S0002-9939-1994-1185270-4.
- **[SWYY85]** I. M. Singer, B. Wong, S.-T. Yau, S. S.-T. Yau, *An estimate of the gap of the first two eigenvalues in the Schrödinger operator*, Ann. Sc. Norm. Super. Pisa Cl. Sci. (4) **12** (1985), no. 2, 319-333.
- **[YZ86]** Q. H. Yu, J. Q. Zhong, *Lower bounds of the gap between the first and second eigenvalues of the Schrödinger operator*, Trans. Amer. Math. Soc. **294** (1986), no. 1, 341-349, doi:10.1090/S0002-9947-1986-0819952-8.
