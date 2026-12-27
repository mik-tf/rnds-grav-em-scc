---
title: "Coupled gravito-electromagnetic quasinormal modes and linearized strong cosmic censorship on Reissner-Nordström-de Sitter black holes"
author: "Michaël Perreault"
description: "On explicit open parameter boxes, a certified mode-free strip beyond the one-half threshold for all coupled gravitational and electromagnetic modes with l at least 2, and certified slow modes on the other side of the threshold."
date: "2026-12-26"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Coupled gravito-electromagnetic modes and strong cosmic censorship"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \numberwithin{theorem}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem\let\c@lemma\c@theorem\let\thelemma\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Linear perturbations of the Einstein-Maxwell equations with a positive cosmological constant, about a Reissner-Nordström-de Sitter black hole, reduce for each $\ell\geq2$ to four scalar wave equations: two coupled gravito-electromagnetic fields in each parity. Whether a perturbation can cross the Cauchy horizon with locally square integrable first derivatives is decided by the slowest quasinormal mode, measured as $\beta=-\mathrm{Im}\,\omega/\kappa_-$, with threshold $\beta=1/2$. We prove statements on both sides of this threshold, each on an explicit open set of parameters $(Q/M,\Lambda M^2)$. On a near-extremal set around $(1.0411,0.1797)$, no coupled mode of either parity, for any $\ell\geq2$, lies in $\mathrm{Im}\,\omega\geq-\tfrac{3}{5}\kappa_-$; every smooth solution of the master equations with finitely many angular modes $\ell\geq2$ is then in $H^{11/10}_{\mathrm{loc}}$ up to the Cauchy horizon, so the $H^1_{\mathrm{loc}}$ form of linearized strong cosmic censorship fails for finite sums of angular modes of the master fields. On a second set, around $(0.8459,0.01193)$, there is a purely damped coupled mode with $\beta<0.08$ and a nonzero singular coefficient at the Cauchy horizon; for smooth data outside a meagre, Haar null set, the solution is not in $H^1_{\mathrm{loc}}$ there. Both parities follow from the odd one by an explicit Darboux transformation, proved here from the potentials alone. The analytic steps are proved by hand, and the remaining finite list of inequalities is verified in interval arithmetic with directed rounding.

**Keywords.** Strong cosmic censorship, quasinormal modes, Reissner-Nordström-de Sitter, gravito-electromagnetic perturbations, Darboux transformation, Cauchy horizon, computer-assisted proof, interval arithmetic.

*Version 1.1, 2026-12-27 (revising v1.0.1, 2026-12-26). DOI: [10.5281/zenodo.25643737](https://doi.org/10.5281/zenodo.25643737). License CC BY 4.0.*

# Introduction {#sec.intro}

## The question {#sec.question}

A charged black hole in a universe with positive cosmological constant has three horizons: a Cauchy horizon at $r_-$, an event horizon at $r_+$ and a cosmological horizon at $r_c$. Beyond the Cauchy horizon the Einstein-Maxwell equations no longer determine the solution from initial data. Strong cosmic censorship, in the formulation of Christodoulou [Chr], asks that for generic data the solution cannot be extended across this horizon even with locally square integrable first derivatives, the least regularity at which the equations make sense weakly.

At the linear level two effects compete. Waves entering the black hole are blueshifted at the rate $\kappa_-$, the surface gravity of the Cauchy horizon, while waves outside decay at the rate of the slowest quasinormal mode. If the slowest mode is $\omega$ and $\beta=-\mathrm{Im}\,\omega/\kappa_-$, solutions behave like $|r-r_-|^{\beta}$ at the Cauchy horizon, and this is in $H^1_{\mathrm{loc}}$ exactly when $\beta>1/2$. The numerical work of Cardoso, Costa, Destounis, Hintz and Jansen [CCDHJ] found $\beta>1/2$ for scalar waves close to extremality. Dias, Reall and Santos [DRS] found that the coupled gravitational and electromagnetic perturbations, the physical ones, violate the conjecture more severely.

Those results are numerical. For a proof one must exclude modes with every $\ell$ and every frequency in a strip, which no finite list of computed modes does. For scalar waves a certified gap of $\tfrac{3}{5}\kappa_-$ at one black hole was announced in [N], and a gap of $\tfrac{4}{5}\kappa_-$ on an open set of parameters was proved in [P]. For the coupled perturbations, Garman [G] encloses individual purely damped modes in small certified intervals, which bounds the gap from above. The present paper treats the coupled perturbations on open sets of parameters, and on both sides of the threshold.

## Setting and results {#sec.results}

Let
$$f(r)=1-\frac{2M}{r}+\frac{Q^2}{r^2}-\frac{\Lambda r^2}{3},\qquad M>0,\ Q\neq0,\ \Lambda>0,\tag{1.1}$$
with three simple positive zeros $r_-<r_+<r_c$. Lengths are measured in units of $r_+$, so the black hole is described by $(r_-/r_+,\,r_c/r_+)$, or equivalently by $(Q/M,\Lambda M^2)$. Let $\kappa_\pm,\kappa_c>0$ be the surface gravities $\tfrac{1}{2}|f'|$ at the three horizons, and let $x$ be the tortoise coordinate, $dx=dr/f$. For $\ell\geq2$ put
$$\mu^2=(\ell-1)(\ell+2),\quad \lambda^2=\ell(\ell+1),\quad q_{1,2}=3M\pm\sqrt{9M^2+4Q^2\mu^2}.\tag{1.2}$$
The odd (axial) perturbations decouple into two equations $u_{xx}+(\omega^2-V)u=0$ with
$$V_i^{\mathrm{odd}}=\frac{f}{r^2}\Big(\lambda^2-\frac{q_i}{r}+\frac{4Q^2}{r^2}\Big),\qquad i=1,2,\tag{1.3}$$
and the even (polar) ones into two equations with potentials $V_i^{\mathrm{even}}$ given in (2.3) below [Cha, KI]. A *quasinormal mode* of a potential $V$ is a number $\omega\in\mathbb{C}$ with a nonzero solution of the form $u=e^{-i\omega x}\cdot(\text{smooth})$ at $r_+$ and $u=e^{i\omega x}\cdot(\text{smooth})$ at $r_c$, smooth meaning smooth as a function of $r$ up to the horizon. The time dependence is $e^{-i\omega t}$, so decaying modes have $\mathrm{Im}\,\omega<0$.

We use three boxes in $(r_-/r_+,\,r_c/r_+)$:

```{=latex}
\begingroup\footnotesize
```

| box | $r_-/r_+$ | $r_c/r_+$ | rectangle in $(Q/M,\ \Lambda M^2)$ inside the image |
|:--|:---------|:---------|:---------------------------|
| $A$ | $[0.9499,0.9501]$ | $[1.999,2.001]$ | $[1.0410750,1.0410758]\times[0.1796745,0.1796763]$ |
| $B$ | $[0.29975,0.30025]$ | $[9.4975,9.5025]$ | $[0.84575,0.84598]\times[0.011932,0.011937]$ |
| $C$ | $0.3\pm2.5\cdot10^{-6}$ | $9.5\pm2.5\cdot10^{-5}$ | $[0.8458646,0.8458666]\times[0.01193447,0.01193452]$ |

: The parameter boxes. The last column is certified by interval arithmetic (`code/params.py`). Box $C$ lies in the interior of box $B$.

```{=latex}
\endgroup
```

The first theorem rules out slow modes on box $A$.

```{=latex}
\begin{theorem}[mode-free strip]\label{thm.gap}
For every Reissner-Nordstr\"om-de Sitter black hole with parameters in box $A$, every $\ell\geq2$, both $i=1,2$ and both parities, there is no quasinormal mode with
\[ \mathrm{Im}\,\omega\ \geq\ -\tfrac{3}{5}\,\kappa_- . \]
\end{theorem}
```

<!-- statement
id: thm.gap
label: PROVED
certificate: code/expected/strip.O2.log
-->

```{=latex}
\begin{theorem}[slow modes]\label{thm.mode}
Let $\ell=2$. For every parameter in box $B$ the potentials $V_1^{\mathrm{odd}}$ and $V_1^{\mathrm{even}}$ have a common quasinormal mode $\omega=-i\beta\kappa_-$ with
\[ 0.0751\ <\ \beta\ <\ 0.0795 . \]
For every parameter in box $C$ the potentials $V_2^{\mathrm{odd}}$ and $V_2^{\mathrm{even}}$ have a common quasinormal mode $\omega=-i\beta\kappa_-$ with $0.0770<\beta<0.0772$. In every case the mode, continued into the black hole, has a nonzero coefficient of the singular branch $|r-r_-|^{\beta}$ at the Cauchy horizon.
\end{theorem}
```

<!-- statement
id: thm.mode
label: PROVED
certificate: code/expected/mode.O2.log
-->

Consequences for the Cauchy horizon are drawn in Section \ref{sec.scc}. A *master field* is a function $\Phi=\sum_m\phi_m(t,r)Y_{\ell m}$ whose coefficients solve $-\partial_t^2\phi+\partial_x^2\phi-V\phi=0$ for one of the four potentials.

```{=latex}
\begin{corollary}[regularity on box $A$]\label{cor.reg}
For parameters in box $A$, let $\Phi$ be a finite sum over $\ell\geq2$ of master fields, of either parity, with smooth data on a spacelike hypersurface crossing the event and cosmological horizons. Then $\Phi$ is in $H^{11/10}_{\mathrm{loc}}$, hence in $H^1_{\mathrm{loc}}$, up to and including the Cauchy horizon.
\end{corollary}
```

<!-- statement
id: cor.reg
label: PROVED
-->

```{=latex}
\begin{corollary}[blow-up on boxes $B$ and $C$]\label{cor.blow}
For $i=1$ and parameters in box $B$, or $i=2$ and parameters in box $C$, and for either parity, the set of smooth data at $\ell=2$ whose master field is in $H^1$ near a given point of the Cauchy horizon is a proper linear subspace of the space of smooth data, meagre in the sense of Baire and Haar null.
\end{corollary}
```

<!-- statement
id: cor.blow
label: PROVED
-->

Figure \ref{fig.par} locates the three parameter boxes inside the region of three horizons.

![The parameter plane. The shaded region has three horizons. Box A and boxes B and C are drawn as markers, since they are too small to show to scale.](figures/parameters.png){#fig.par width=88%}

<!-- audio-description
A region of the plane with charge over mass horizontally and the cosmological constant times mass squared vertically. A blue square next to the right edge marks box A, where no slow mode exists. A red disc near the bottom marks boxes B and C, where slow modes exist.
-->

The numerical checks in [CCDHJ, DRS] study both the near-extremal corner around box $A$ and smaller-charge black holes such as boxes $B$ and $C$.

## Scope {#sec.scope}

*What is not claimed.* Four limits should be kept in mind.

First, the results concern the gauge invariant master fields. The metric and electromagnetic perturbations are recovered from them by differential operators [KI], and the regularity of a metric perturbation also depends on the gauge; [DRS] discusses this in detail. We make no statement about the metric in an optimal gauge.

Second, Corollary \ref{cor.reg} is a statement at finitely many $\ell$. Theorem \ref{thm.gap} is uniform in $\ell$, but a statement for general smooth data would also need resolvent bounds for the coupled system uniform in $\ell$, which we do not address. The case $\ell=1$, where one coupled field remains, is discussed in Remark 2.3 and is not part of the theorems.

Third, everything is linear, on a fixed background, and for smooth data; the nonlinear evolution in spherical symmetry is studied numerically in [LZCCN]. For rough data the conclusion on box $A$ changes [DSR], and continuity up to the Cauchy horizon holds in all cases considered here [HV], so the $C^0$ form of the conjecture is not at stake.

Fourth, the mode of Theorem \ref{thm.mode} is not claimed to be the slowest one. On box $B$ floating-point computations show oscillating modes, attached to the photon sphere, with still smaller $\beta$. For Corollary \ref{cor.blow} any mode with $\beta<1/2$ and a nonzero singular coefficient suffices.

The boxes are ratios of lengths. Since the zeros of $f$ are simple, they depend smoothly on $(M,Q,\Lambda)$, and the interior of each box corresponds to an open set of black holes in the full three-parameter family.

# Both parities from one {#sec.darboux}

The equality of the odd and even spectra was found by Chandrasekhar for $\Lambda=0$ [Cha] and extended to $\Lambda>0$ by Mellor and Moss [MM]; see also [KI, DRS]. We give a short proof for all $\Lambda$ which uses only the potentials. Fix $\ell\geq2$ and $q\in\{q_1,q_2\}$. From (1.2), $q\neq0$ and
$$q^2=6Mq+4Q^2\mu^2.\tag{2.1}$$
Put $k=\mu^2(\mu^2+2)$ and
$$F=\frac{f}{r(\mu^2r+q)},\qquad W=qF+\frac{k}{2q}.\tag{2.2}$$

```{=latex}
\begin{lemma}\label{lem.darboux}
Where $\mu^2r+q\neq0$, with $W_x=f\,W_r$,
\[ W^2-W_x-\frac{k^2}{4q^2}=V^{\mathrm{odd}},\qquad W^2+W_x-\frac{k^2}{4q^2}=V^{\mathrm{even}}, \]
where $V^{\mathrm{odd}}$ is {\rm(1.3)} and $V^{\mathrm{even}}$ is {\rm(2.3)}. The same root $q$ appears in both.
\end{lemma}
```

<!-- statement
id: lem.darboux
label: PROVED
certificate: code/expected/darboux.log
-->

*Proof.* The second identity is the definition of the even potential in the form
$$V_i^{\mathrm{even}}=q_ifF_r+q_i^2F^2+kF,\qquad q=q_i\text{ in }F,\tag{2.3}$$
which is the Kodama-Ishibashi potential [KI] in four dimensions; at $Q=0$, $q=6M$ it is the Zerilli potential with cosmological constant. For the first, expanding the square gives $W^2-k^2/(4q^2)=q^2F^2+kF$, so the claim is
$$q^2F^2+kF-qfF_r=\frac{f}{r^2}\Big(\lambda^2-\frac{q}{r}+\frac{4Q^2}{r^2}\Big).$$
Let $D=\mu^2r+q$. Division by $f$ and multiplication by $r^2D^2$ turn this into
$$q^2f+k\,rD-q\,rDf_r+q\,f\,(2\mu^2r+q)=D^2\Big(\lambda^2-\frac{q}{r}+\frac{4Q^2}{r^2}\Big).$$
Both sides are polynomials in $r$ and $1/r$. The terms in $\Lambda$ cancel on the left, since $f=-\Lambda r^2/3$ contributes $-\tfrac{\Lambda r^2}{3}(2q^2+2\mu^2qr-2qD)=0$. The coefficients of $r^2$ and $r^1$ agree because $\lambda^2=\mu^2+2$ and $k=\mu^2\lambda^2$. In the remaining coefficients $M$ is eliminated by (2.1), after which they agree. The script `code/darboux_proof.py` carries out the expansion exactly. $\square$

```{=latex}
\begin{theorem}[isospectrality]\label{thm.iso}
Let $\ell\geq2$ and suppose $\mu^2r+q\neq0$ on $[r_-,r_c]$. For $\omega\neq\pm ik/(2|q|)$ the maps
\[ u\mapsto u_x+Wu,\qquad v\mapsto -v_x+Wv \]
are, up to a nonzero factor, inverse bijections between the solutions of the odd and the even equation. They carry quasinormal modes to quasinormal modes, and preserve the vanishing or not of the coefficient of each branch at each of the three horizons.
\end{theorem}
```

<!-- statement
id: thm.iso
label: PROVED
-->

*Proof.* Let $A=\partial_x+W$ and $A^*=-\partial_x+W$. By Lemma \ref{lem.darboux}, with $c=k/(2|q|)$,
$$A^*A=-\partial_x^2+V^{\mathrm{odd}}+c^2,\qquad AA^*=-\partial_x^2+V^{\mathrm{even}}+c^2.\tag{2.4}$$
If $u$ solves the odd equation then $A^*Au=(\omega^2+c^2)u$, hence $AA^*(Au)=(\omega^2+c^2)Au$, and $Au$ solves the even equation. The factor $\omega^2+c^2$ is nonzero, so $A$ and $A^*$ are bijections. For the horizons, $W$ is a smooth function of $r$ on $[r_-,r_c]$ and $\partial_x=f\partial_r$. If $u=e^{\pm i\omega x}h(r)$ with $h$ smooth at a horizon $r_h$, then $Au=e^{\pm i\omega x}(\pm i\omega h+fh_r+Wh)$ is of the same form, with leading coefficient $(\pm i\omega+k/(2q))h(r_h)$, and this factor vanishes only if $\omega^2=-c^2$. Thus each branch is mapped to the same branch by a nonzero factor. $\square$

The hypothesis holds on our boxes. Since $q_1>0$, it is clear for $q_1$. For $q_2$, the relation $q_1q_2=-4Q^2\mu^2$ gives $\mu^2r+q_2=\mu^2(r-4Q^2/q_1)$, and $4Q^2<r_-\,q_1$ holds at $\ell=2$ on all three boxes by `code/params.py`, hence for all $\ell\geq2$ since $q_1$ increases with $\ell$.

The two excluded frequencies are harmless. On box $A$, $k/(2|q|)$ is at least $137\,\kappa_-$ for $\ell=2$ and increases with $\ell$, because $k$ grows like $\ell^4$ and $|q|$ at most like $\ell$. On box $B$ with $q_1$ it is at least $0.64\,\kappa_-$, and on box $C$ with $q_2$ at least $3.2\,\kappa_-$, away from the modes of Theorem \ref{thm.mode}. The point $+ik/(2|q|)$ in the upper half plane needs one more line for the even equation: a mode $v$ there decays exponentially at both ends, so $AA^*v=0$ gives $\int|A^*v|^2dx=0$ and $v=C\exp\int W\,dx$. But $W$ tends to the same nonzero number $k/(2q)$ at both ends, so this function grows at one of them, and $C=0$.

From here on we work with the odd potentials only and write $V=V_i^{\mathrm{odd}}$, $q=q_i$.

*Remark 2.3 (the case $\ell=1$).* For $\ell=1$ there is one coupled field in each parity, with $\mu=0$ and $q=6M$: the axial field has potential $W^2-W_x=\tfrac{f}{r^2}(2-\tfrac{6M}{r}+\tfrac{4Q^2}{r^2})$ and the polar field has potential $W^2+W_x=ff_r/r$ (the scalar $\ell=0$ potential), where $W=f/r$. The two are therefore isospectral away from $\omega=0$. A gap for scalar waves which includes $\ell=0$, such as that of [P] on its box, thus controls this field too, except at $\omega=0$.

# Proof of the mode-free strip {#sec.gap}

Write $\omega=\sigma-ia$. Since $V$ is real, $u\mapsto\bar u$ maps modes at $\omega$ to modes at $-\bar\omega$, and we may take $\sigma\geq0$. We must exclude $0\leq a\leq\tfrac{3}{5}\kappa_-$; the upper half plane is covered by Lemma \ref{lem.out}. On box $A$ the program certifies $a<0.6921\,\kappa_+$ and $\kappa_c>6.29\,\kappa_+$, so $a<\kappa_+,\kappa_c$. The two local exponents at each horizon then differ by a number with real part less than one in absolute value, and the solution of the form required for a mode is unique up to a factor. The method is that of [P], extended to a potential which depends on $\ell$ through $q$ as well.

```{=latex}
\begin{lemma}\label{lem.out}
On box $A$, $V>0$ on $(r_+,r_c)$ for all $\ell\geq2$, and there is no mode with $\mathrm{Im}\,\omega\geq0$.
\end{lemma}
```

<!-- statement
id: lem.out
label: PROVED
-->

*Proof.* The bracket in (1.3) is at least $\lambda^2$ if $q=q_2<0$. If $q=q_1$, its derivative in $r$ is $(q_1r-8Q^2)/r^3$, which is positive for $r\geq1$ since $q_1\geq6.52>5.59\geq8Q^2$ on the box; so the bracket is smallest at $r_+=1$. For $\ell\geq5$ the program certifies that $B(1)>0$ directly, and for $\ell=2,3,4$ the certified `part=0` bounds give $M\leq0.8032$ and $Q^2\in[0.6973,0.6986]$, whence $q_1(2)<6.54$, $q_1(3)<8.22$ and $q_1(4)<9.90$, so $B(1)=\lambda^2-q_1(\ell)+4Q^2>2.24>0$ for $\ell=2,3,4$ (the program also checks $B(r_{\mathrm{ph}})>0$ directly for $\ell=2,3,4$). If $\mathrm{Im}\,\omega>0$, a mode decays exponentially at both ends and $\int(|u_x|^2+V|u|^2)=\omega^2\int|u|^2$. The left side is positive, so $\omega^2>0$, a contradiction. If $\omega\neq0$ is real, $\mathrm{Im}(u_x\bar u)$ is constant, and equals $-\omega|u|^2$ at $r_+$ and $\omega|u|^2$ at $r_c$, so $u$ vanishes at both ends in the leading coefficient and hence identically. If $\omega=0$, $u$ is smooth at both ends, $u_x\to0$, and the energy identity gives $u=0$. $\square$

## A monotone quantity on a complex contour {#sec.monotone}

Let $w=\log\tfrac{r-r_+}{r_c-r}$ and $J=dx/dw$, which is a rational function of $r$. Solutions are analytic in the strip $|\mathrm{Im}\,w|<\pi$ up to the first image of the other singular points $0,r_-$ and the fourth zero of $f$. Take a contour $w=t+ih(t)$, $h$ real and piecewise linear or smooth, inside the region of analyticity, and put $\mathbf q=J(1+ih')$, so $u_t=\mathbf q\,u_x$. For a complex function $m(t)$ and a real function $P(t)$, both piecewise smooth with $m/(1+ih')$ and $P$ continuous, a direct computation gives
$$\frac{d}{dt}\Big[\mathrm{Re}\Big(\frac{m}{\mathbf q}u_x\bar u\Big)+P|u|^2\Big]=\mathcal A|u_t|^2+\mathrm{Re}\big((\mathbf c+2P)u_t\bar u\big)+(\mathcal B+P_t)|u|^2,\tag{3.1}$$
$$\mathcal A=\mathrm{Re}\frac{m}{\mathbf q^2},\qquad \mathcal B=\mathrm{Re}\big(m(V-\omega^2)\big),\qquad \mathbf c=\frac{(m/\mathbf q)_t}{\mathbf q}.$$
The right side is positive wherever $u\neq0$ if
$$\mathcal A>0,\qquad \mathcal B+P_t-\frac{|\mathbf c+2P|^2}{4\mathcal A}>0.\tag{3.2}$$
If moreover the contour is tilted at both ends so that the mode decays along it, which holds when the slope of $h$ exceeds $a/\sigma$ in the proper direction, the bracket in (3.1) tends to $0$ at both ends. It would then be strictly increasing from $0$ to $0$, so there is no mode. This is the classical idea of complex scaling [SBZ] with a multiplier.

To treat all large $\ell$ and $\sigma$ together we scale. Let $U=f/r^2$, $d=1/\sigma$ and $P=\sigma P_1$. Let $r_{\mathrm{ph}}$ be the photon sphere, the maximum of $U$ on $(r_+,r_c)$, let $s_c^2=U(r_{\mathrm{ph}})$ and
$$\Lambda_{\mathrm{eff}}=\lambda^2-\frac{q}{r_{\mathrm{ph}}}+\frac{4Q^2}{r_{\mathrm{ph}}^2},\qquad y=\frac{\Lambda_{\mathrm{eff}}\,s_c^2}{\sigma^2}.$$
Then
$$V=\Lambda_{\mathrm{eff}}\,U\,\Big(1+\tfrac{q}{\Lambda_{\mathrm{eff}}}\big(\tfrac{1}{r_{\mathrm{ph}}}-\tfrac{1}{r}\big)+\tfrac{4Q^2}{\Lambda_{\mathrm{eff}}}\big(\tfrac{1}{r^2}-\tfrac{1}{r_{\mathrm{ph}}^2}\big)\Big).\tag{3.3}$$
Because $|q|$ grows only like $\lambda$, the term with $q$ in $V/\sigma^2$ is of first order in $d$ and the term with $4Q^2$ is of second order. After division by $\sigma^2$, the left side of (3.2) becomes $g_0+dN_1+d^2N_2$, where $g_0,N_1,N_2$ depend on $y$, on the contour, and on bounded quantities. For $0\leq d\leq d_0$ it is at least
$$g_0+\min\big(0,\;d_0(N_1+d_0\min(N_2,0))\big),\tag{3.4}$$
so one inequality over a compact set of $(y,t)$ and parameters covers infinitely many $\ell$ and all large $\sigma$.

## The five parts {#sec.parts}

![Quasinormal modes of the odd potentials at a point of box A, from the floating-point cross-check, for l from 2 to 8. The strip certified by Theorem 1.1 is shaded. The computed modes lie near 2.5 units of the surface gravity, far below the strip.](figures/plane.png){#fig.plane width=92%}

<!-- audio-description
The complex frequency plane in units of the surface gravity of the Cauchy horizon. A shaded strip from zero to minus 0.6 contains the threshold line at minus one half and no mode. Two families of modes, crosses and plus signs, lie along a horizontal line near minus 2.5.
-->

Small $\ell$ are $\ell=2,3,4$ for $q_1$ and $\ell=2,3$ for $q_2$; the others are large. Small $\ell$ with $\sigma\leq48\kappa_+$ are treated by part C5, and with $\sigma\geq48\kappa_+$ by C2. For large $\ell$, C2 covers $y\leq1/1.21$, C1 covers $[1/1.21\cdot(1-10^{-12}),\,1/0.49\cdot(1+10^{-12})]$ (strictly overlapping the adjacent parts in binary64 arithmetic), and C3 with C4 cover $y\geq1/0.49$.

**C1, near the top of the barrier.** Here the contour passes through the photon sphere, with $h=0$ there, and leaves the real axis in opposite directions on the two sides, with $m$ purely imaginary at the photon sphere. This is the complex scaling adapted to a nondegenerate maximum. The double zero of $U-s_c^2$ at $r_{\mathrm{ph}}$ is divided out exactly,
$$U-s_c^2=\frac{(r-r_{\mathrm{ph}})^2(K_2r^2+K_1r+K_0)}{r^4},$$
with $K_2=-(\Lambda/3+s_c^2)$, $K_1=2r_{\mathrm{ph}}K_2$, $K_0=Q^2/r_{\mathrm{ph}}^2$, so that no cancellation is left to the arithmetic.

**C2, above the barrier.** The same shape of contour is used, with $\sigma^2$ exceeding the maximum of the leading part of $V$. C2 is executed in a single run covering all $\ell\geq2$ with $y\leq1/1.21$ and $\sigma\geq48\kappa_+$; the cut inequalities verified by the program imply that this single run simultaneously covers $y\leq1/1.21$ for all large $\ell$ and $\sigma\geq48\kappa_+$ for all small $\ell$.

**C3, below the barrier.** Two half contours are used. The left one starts at $r_+$ and ends on the real axis at a point where $V>\sigma^2$; the right one starts at $r_c$ and ends in the same way. On them $P=0$ at the real end, and $m/\mathbf q>0$ there. Monotonicity from zero gives $\mathrm{Re}(u_x\bar u)>0$ at the end of the left half for the solution of mode type at $r_+$, and $\mathrm{Re}(u_x\bar u)<0$ at the end of the right half for the one at $r_c$. In between, on the real axis,
$$\big(\mathrm{Re}(u_x\bar u)\big)_x=|u_x|^2+(V-\sigma^2+a^2)|u|^2\geq0,\tag{3.5}$$
so the two signs cannot belong to the same function. The barrier between the two end points is certified with (3.3) and the monotonicity of the bracket in (1.3) used above, together with the fact that $U$ has a single maximum. The left half is used for $\sigma\geq3\kappa_+$ and the right half for $\sigma\geq20\kappa_+$.

**C4, low frequency.** For smaller $\sigma$ the two halves are replaced by tubes for the logarithmic derivative. Near $r_+$ write $u_x/u=-i\omega+fp$. Then $p$ solves
$$p_t=J\Big[\frac{1}{r^2}\Big(\lambda^2-\frac{q}{r}+\frac{4Q^2}{r^2}\Big)-(f_r-2i\omega)p-fp^2\Big],\tag{3.6}$$
and similarly at $r_c$. A disc about an approximate solution is entered at the horizon, where the field points strictly inwards because $a<\kappa_+,\kappa_c$, and is continued by a scalar differential inequality. At the end of each tube $\mathrm{Re}(u_x/u)$ has the sign required for (3.5) while $V>\sigma^2$. The values $\ell<20$ are treated one by one and all $\ell\geq20$ together, by 32 intervals of $1/\lambda^2\in[0,1/420]$. A left half from C3 may be combined with a right half from C4 and conversely.

**C5, small $\ell$.** For the five pairs $(q,\ell)$ in the small list and $0\leq\sigma\leq48\kappa_+$, both tubes are continued to a common point. There the difference of the two logarithmic derivatives is
$$f\,(p_L+p_R)-2i\omega,\tag{3.7}$$
and the program certifies that it stays away from $0$ for all $(\sigma,a)$. Both tubes are bounded, so neither solution vanishes at that point, and a mode would be a zero of (3.7).

```{=latex}
\begin{lemma}[computation]\label{lem.strip}
For all parameters in box $A$ and both $q=q_1,q_2$, the inequalities of parts C1 to C5 hold, with the margins of Table 2.
\end{lemma}
```

<!-- statement
id: lem.strip
label: PROVED
certificate: code/expected/strip.O2.log
-->

*Proof of Lemma \ref{lem.strip}.* The 60 runs across the four tiles of box $A$ pass with the margins shown in Table 2 (`code/expected/strip.O2.log`). $\square$

| part | region | margin, $q_1$ | margin, $q_2$ |
|:-----|:---------------------------|---------:|---------:|
| C1 | $1/1.21\leq y\leq1/0.49$ | 0.01753 | 0.01637 |
| C2 | $y\leq1/1.21$, or $\sigma\geq48\kappa_+$ | 0.002839 | 0.01509 |
| C3 left | $y\geq1/0.49$, $\sigma\geq3\kappa_+$ | 0.001746 | 0.01299 |
| C3 right | $y\geq1/0.49$, $\sigma\geq20\kappa_+$ | 0.07265 | 0.05102 |
| C4 left | $\sigma\leq3\kappa_+$ | 0.01505 | 0.001833 |
| C4 right | $\sigma\leq20\kappa_+$ | 2.796 | 6.783 |
| C5 | small $\ell$, $\sigma\leq48\kappa_+$ | 0.007585 | 0.004933 |

: Certified lower bounds, rounded down, over box $A$. Each part has its own normalisation, so margins of different parts are not comparable. The box is cut into four tiles; there are 60 runs, all of which pass.

*Proof of Theorem \ref{thm.gap}.* By Lemma \ref{lem.out} and the symmetry we may take $0\leq a\leq\tfrac{3}{5}\kappa_-$ and $\sigma\geq0$. For small $\ell$, C5 and C2 cover all $\sigma$. For large $\ell$, C2 and C1 cover $y\leq1/0.49$. For $y\geq1/0.49$, one of C3 left and C4 left, and one of C3 right and C4 right, apply at each $\sigma$, and (3.5) excludes a mode. This proves the statement for both odd potentials. For the even ones use Theorem \ref{thm.iso} and the paragraphs after it. $\square$

# Proof of the existence of slow modes {#sec.mode}

Let $\ell=2$ and $\omega=-iA$, $A=\beta\kappa_-$, $\beta>0$. The equation is real, so its solutions can be taken real, and existence of a mode becomes a change of sign.

## Series with a certified remainder {#sec.series}

Let $r_0$ be a horizon and $z=(r-r_0)/(r-r_b)$, where $r_b$ is another zero of $f$ chosen so that $|z|<1$ on the interval needed, with the remaining singular points outside the disc. The solutions of the form needed are $u=|z|^{e}h(z)$ with $h$ analytic, $h(0)=1$ and
$$e=-\frac{A}{2\kappa_+}\ \text{ at }r_+,\qquad e=-\frac{A}{2\kappa_c}\ \text{ at }r_c,\qquad e=-\frac{A}{2\kappa_-}\ \text{ at }r_-.\tag{4.1}$$
The first two are the branches in the definition of a mode. The third is the branch that is smooth across the Cauchy horizon, as explained in Section \ref{sec.scc}. With $\theta=z\,d/dz$, the equation becomes $z^2u_{zz}+z\,\mathsf p\,u_z+\mathsf q\,u=0$ with $\mathsf p,\mathsf q$ analytic at $0$, and the coefficients of $h$ satisfy
$$h_n=-\frac{1}{n(n+2e)}\sum_{k<n}\big[(k+e)\,\mathsf p_{n-k}+\mathsf q_{n-k}\big]h_k,\qquad n\geq1.\tag{4.2}$$
This is a fixed point equation $h=\mathbf e_0+Kh$ in a weighted $\ell^1$ space. The program takes an approximate inverse of $1-K$ on the first 80 coefficients and the identity on the tail, and bounds the norm $\eta$ of the defect. If $\eta<1$ the exact solution is within an explicit distance of the approximate one, and this gives enclosures of $h$ and $h'$ at a point inside the disc.

## Two Wronskians {#sec.wronskians}

Let $u_+$, $u_c$ and $u_-$ be the three solutions selected by (4.1). At a point in $(r_+,r_c)$ let $W_0(\beta)$ be the Wronskian of $u_+$ and $u_c$, and at a point in $(r_-,r_+)$ let $W_{\mathrm{CH}}(\beta)$ be that of $u_+$ and $u_-$, where $u_+$ is continued through the event horizon by the same function $h$. Both are taken up to explicit nonzero factors, and are continuous in $\beta$ and the parameters. A zero of $W_0$ is a mode. If $W_{\mathrm{CH}}\neq0$ there, the mode contains the singular branch at the Cauchy horizon.

```{=latex}
\begin{lemma}[computation]\label{lem.mode}
Cut box $B$ into $2500$ tiles for $q_1$, and box $C$ into $400$ tiles for $q_2$. On each tile there is an interval $[\beta_0,\beta_1]$ such that, for every parameter in the tile, $W_0(\beta_0)$ and $W_0(\beta_1)$ have opposite signs and $W_{\mathrm{CH}}\neq0$ on $[\beta_0,\beta_1]$. The bounds of Table 3 hold.
\end{lemma}
```

<!-- statement
id: lem.mode
label: PROVED
certificate: code/expected/mode.O2.log
-->

Table 3 summarizes the certified intervals across all tiles of boxes $B$ and $C$.

| quantity | $q_1$ on box $B$ | $q_2$ on box $C$ |
|:-----------------------------|:------------------|:------------------|
| all brackets $[\beta_0,\beta_1]$ lie in | $[0.0751528,0.0794978]$ | $[0.0770050,0.0771084]$ |
| $\lvert W_0\rvert$ at the bracket ends, at least | 425.4 | 1160.7 |
| $\lvert W_{\mathrm{CH}}\rvert$ on the brackets, at least | 12.20 | 12.22 |
| $A/\kappa_+$ in | $[0.8514,0.8980]$ | $[0.8711,0.8723]$ |
| $A/\kappa_c$ in | $[3.4005,3.5826]$ | $[3.4772,3.4819]$ |
| norm $\eta$ of the defect, at most | 0.4317 | 0.1579 |

: Certified values for the slow modes, rounded outwards.

In particular $n+2e=n-A/\kappa_+$ and $n-A/\kappa_c$ do not vanish for any integer $n\geq1$, so the solutions in (4.1) are well defined, and nothing in (4.2) is singular.

![The Wronskian of the solutions from the event and cosmological horizons at the centre of boxes B and C, for the two coupled fields. A zero is a mode. Floating-point illustration.](figures/matching.png){#fig.match width=88%}

<!-- audio-description
Two decreasing curves against beta between 0.0705 and 0.0785. Both cross zero close to beta equal to 0.077, the dashed curve for the second field slightly before the solid one for the first.
-->

*Proof of Theorem \ref{thm.mode}.* By Lemma \ref{lem.mode} and the intermediate value theorem, for each parameter $W_0$ vanishes at some $\beta$ in the bracket of its tile, which gives a mode of the odd potential, with $W_{\mathrm{CH}}\neq0$. Since $\beta<0.08$ and the excluded frequencies of Theorem \ref{thm.iso} have modulus at least $0.64\,\kappa_-$, that theorem gives the same mode of the even potential, again with a nonzero coefficient of the singular branch. $\square$

# The Cauchy horizon {#sec.scc}

Inside the black hole $f<0$ and $x$ runs from $-\infty$ at $r_+$ to $+\infty$ at $r_-$. The coordinate $t+x$ is regular across the future event horizon, and tends to $+\infty$ at the part of the Cauchy horizon that is reached by late infalling waves; there $t-x$ is regular. Near $r_-$,
$$x=-\frac{1}{2\kappa_-}\log(r-r_-)+\text{smooth}.\tag{5.1}$$
Therefore $e^{-i\omega t}e^{i\omega x}h(r)$, with $h$ smooth, is smooth across this horizon, and in the case $\omega=-iA$ this is the exponent $-A/(2\kappa_-)$ in (4.1). The other branch, $e^{-i\omega t}e^{-i\omega x}h(r) = e^{-i\omega(t-x)}e^{-2i\omega x}h(r)$, equals a smooth function of $(t-x,r)$ times $(r-r_-)^{+i\omega/\kappa_-}$, of modulus $(r-r_-)^{\beta}$.

*Proof of Corollary \ref{cor.reg}.* Write the finite sum as $\Phi=\sum_{\ell=2}^L\sum_{|m|\leq\ell}\Phi_{\ell m}$ (in either parity) and treat each spherical harmonic component $\Phi_{\ell m}(t,r,\theta,\varphi)=\phi(t,r)Y_{\ell m}(\theta,\varphi)$ separately. Dividing the master equation by $f$ gives the smooth-coefficient wave equation $L_\ell\phi:=-\frac{1}{f}\partial_t^2\phi+\partial_r(f\partial_r\phi)-\mathcal V(r)\phi=0$ (equivalently $(\Box_g-\mathcal U)(\phi/r\,Y_{\ell m})=0$ with $\mathcal U=\mathcal V-\lambda^2/r^2-f_r/r$), where
$$\mathcal V(r):=\frac{V(r)}{f(r)}\tag{5.2}$$
extends analytically in $r$ across $[r_-,r_c+\epsilon_c]$ for small $\epsilon_c>0$: this is clear for the odd potentials (1.3), and for the even ones it follows from (2.3) and $\mu^2 r+q\neq0$. We carry out the horizon-regular resolvent estimate and weighted interior propagation explicitly on this fixed-$(\ell,m)$ sector (matching the microlocal framework of [Va13, Section 4] and [HV, Proposition 2.17, Theorem 2.24, Sections 2.6-2.7]).

**Step 1: horizon-crossing time function and cutoff forcing.** Fix $\gamma_0>0$ with $\gamma_0\sup_{[r_+,r_c]}f<1$, and choose a smooth radial function $T'(r)$ on $(r_-,r_c+\epsilon_c]$ satisfying $T'(r)=1/f(r)-\gamma_0$ on $(r_-,r_++\epsilon_0]$, $T'(r)=-1/f(r)+\gamma_0$ on $[r_c-\epsilon_0,r_c+\epsilon_c]$, and $|f(r)T'(r)|<1$ on $(r_+,r_c)$. Then $t_*:=t+T(r)$ is smooth across both future horizons $\mathcal H_+$ and $\mathcal H_c$ with $g^{-1}(dt_*,dt_*)=-(1-f^2(T')^2)/f<0$ everywhere on $(r_-,r_c+\epsilon_c]$ (specifically $-2\gamma_0+\gamma_0^2 f\le -2\gamma_0<0$ on $(r_-,r_+]$). Adjusting the additive constants of $T$ and the exterior tortoise coordinate $x$ so that $T(r)=x(r)-\gamma_0(r-r_+)$ near $r_+$ and $T(r)=-x(r)+\gamma_0(r-r_c)$ near $r_c$, and setting $x_{\mathrm{int}}(r):=T(r)+\gamma_0(r-r_+)$ on $(r_-,r_+)$ (so $dx_{\mathrm{int}}/dr=1/f<0$, $x_{\mathrm{int}}\to-\infty$ at $r_+$, $x_{\mathrm{int}}\to+\infty$ at $r_-$), we have $t_*=v-\gamma_0(r-r_+)$ on $(r_-,r_++\epsilon_0]$ where $v=t+x_{\mathrm{int}}$ is regular across $\mathcal H_+$.

Let $\Sigma$ be the initial spacelike hypersurface crossing $\mathcal H_+$ and $\mathcal H_c$, entering the black hole interior down to some $r_\Sigma<r_+$. Fix any $r_1\in(r_\Sigma,r_+)$ and small $\epsilon_c>0$ so that $\Sigma$ crosses $X_1:=[r_1,r_c+\epsilon_c]$ as a smooth graph $t_*=\tau_\Sigma(r)$. Choose $T_0>\max_{X_1}\tau_\Sigma$; since $t_*$ is a global time function and past-directed causal curves cannot leave $[r_1,r_c]$ across $r_1$ or $\mathcal H_c$, the slab $\{t_*\ge T_0,\,r\in[r_1,r_c]\}$ lies in $D^+(\Sigma)$ (and similarly on $X_1$ for small $\epsilon_c$). Take $\chi(t_*)\in C^\infty(\mathbb R)$ with $\chi=0$ for $t_*\le T_0$ and $\chi=1$ for $t_*\ge T_0+1$, and set $\tilde\phi:=\chi(t_*)\phi$. Then $\tilde\phi$ solves $L_\ell\tilde\phi=F:=[L_\ell,\chi(t_*)]\phi$ on $[T_0,\infty)\times X_1$ with $F\in C^\infty$ supported in $t_*\in[T_0,T_0+1]$. Because $f(r_1)<0$ and $f(r_c+\epsilon_c)<0$, both lateral endpoints of $X_1$ are spacelike exit boundaries with positive outward energy flux, so standard energy estimates and 1D Sobolev embedding yield $\|\tilde\phi(t_*,\cdot)\|_{C^k(X_1)}\le C_k e^{C_0 t_*}$ for all $k\ge0$ and some $C_0>0$. Thus the Fourier-Laplace transform $\widehat\phi(\omega,r):=\int_{T_0}^\infty e^{i\omega t_*}\tilde\phi(t_*,r)\,dt_*$ is holomorphic in $\mathrm{Im}\,\omega>C_0$ with values in $C^\infty(X_1)$ and satisfies
$$\widehat L_\ell(\omega)\widehat\phi:=\partial_r(f\partial_r\widehat\phi)-2i\omega fT'\partial_r\widehat\phi+\bigl(-i\omega(fT')'+\omega^2 a_0-\mathcal V\bigr)\widehat\phi=\widehat F(\omega,r),\tag{5.3}$$
where $a_0:=(1-f^2(T')^2)/f>0$ is smooth on $X_1$, while $\widehat F(\omega,r):=\int_{T_0}^{T_0+1}e^{i\omega t_*}F(t_*,r)\,dt_*$ is entire in $\omega$ and satisfies $\|\widehat F(\omega,\cdot)\|_{C^k(X_1)}\le C_{N,k,B}\langle\omega\rangle^{-N}$ for every $N,k\ge0$ on every strip $|\mathrm{Im}\,\omega|\le B$.

**Step 2: conjugated exterior Green kernel and interior propagation through $\mathcal H_+$ and $\mathcal H_c$.** On box $A$, Section \ref{sec.gap} certifies $\frac{3}{5}\kappa_-<0.6921\kappa_+<\min(\kappa_+,\kappa_c)$ (since $\kappa_c>6.29\kappa_+$), so we may fix $\gamma_1\in(\frac{3}{5}\kappa_-,\min(\kappa_+,\kappa_c,\kappa_-))$. On $(r_+,r_c)$, setting $u(x)=e^{-i\omega T(r)}v(r)$ conjugates (5.3) to $(\partial_x^2+\omega^2-V)u=f e^{-i\omega T}\widehat F$. Since $V(r(x))=O(e^{2\kappa_+ x})$ as $x\to-\infty$ and $O(e^{-2\kappa_c x})$ as $x\to+\infty$, Volterra iteration on $(-\infty,0]$ and $[0,\infty)$ yields Jost solutions $f_-(x,\omega)=e^{-i\omega x}(1+O(|\omega|^{-1}))$ on $x\le0$ and $f_+(x,\omega)=e^{i\omega x}(1+O(|\omega|^{-1}))$ on $x\ge0$, holomorphic in $\mathrm{Im}\,\omega>-\gamma_1$ with Wronskian $W(\omega)=f_-f_+'-f_-'f_+=2i\omega(1+O(|\omega|^{-1}))$ uniformly in $\mathrm{Im}\,\omega\ge-\gamma_1$ as $|\mathrm{Re}\,\omega|\to\infty$. Furthermore, matching to the complementary Jost solutions $\tilde f_\pm(x,\omega)=e^{\mp i\omega x}(1+O(|\omega|^{-1}))$ at $x=0$ gives $|f_\pm(x,\omega)|\le Ce^{\alpha|x|}$ for all $x\in\mathbb R$ when $\mathrm{Im}\,\omega=-\alpha\in[-\gamma_1,0]$, and $|f_-(x,\omega)|\le Ce^{\tau x}$, $|f_+(x,\omega)|\le Ce^{-\tau x}$ when $\tau=\mathrm{Im}\,\omega\ge0$. Since $W(\omega)=0$ on $\mathrm{Im}\,\omega>-\gamma_1$ iff $\omega$ is a quasinormal mode of $V$, Theorem \ref{thm.gap} excludes all zeros in $\mathrm{Im}\,\omega\ge-\frac{3}{5}\kappa_-$, and the high-frequency asymptotics of $W$ leave at most finitely many zeros in $\mathrm{Im}\,\omega\ge-\gamma_1$, all strictly below $-\frac{3}{5}\kappa_-$. Hence there exists $\alpha_\ell\in(\frac{3}{5}\kappa_-,\gamma_1)$ such that $W(\omega)\neq0$ and $|W(\omega)|\ge c\langle\omega\rangle$ throughout $\mathrm{Im}\,\omega\ge-\alpha_\ell$.

For $\mathrm{Im}\,\omega>C_0$, $u=e^{-i\omega T}\widehat\phi\in L^2(\mathbb R_x)$, so transforming the unique $L^2$-resolvent back to $r\in(r_+,r_c)$ (where $f(r')e^{-i\omega T(r')}\widehat F(\omega,r')\,dy=e^{-i\omega T(r')}\widehat F(\omega,r')\,dr'$) gives $\widehat\phi(\omega,r)=\int_{r_+}^{r_c}\widetilde G(r,r';\omega)\widehat F(\omega,r')\,dr'$, with conjugated Green kernel
$$\widetilde G(r,r';\omega)=\frac{e^{i\omega(T(r)-T(r'))}}{W(\omega)}\begin{cases}f_+(x,\omega)f_-(y,\omega),&r'\le r,\\f_-(x,\omega)f_+(y,\omega),&r'\ge r.\end{cases}\tag{5.4}$$
Fix $C_1>C_0$. For $\tau=\mathrm{Im}\,\omega\in[0,C_1]$, checking the three orderings of $(x,y)$ relative to $0$ yields $|\widetilde G(r,r';\omega)|\le C\langle\omega\rangle^{-1}$. For $\tau=-\alpha\in[-\alpha_\ell,0]$, the factor $|e^{i\omega T(r)}|\asymp e^{-\alpha|x|}$ cancels the $e^{\alpha|x|}$ growth of $f_\pm(x,\omega)$ completely, while $|e^{-i\omega T(r')}f_\pm(y,\omega)|\le Ce^{2\alpha|y|}\asymp (r'-r_+)^{-\alpha/\kappa_+}+(r_c-r')^{-\alpha/\kappa_c}$. Hence uniformly on the entire pole-free strip $\mathrm{Im}\,\omega\in[-\alpha_\ell,C_1]$,
$$|\widetilde G(r,r';\omega)|\le\frac{C}{\langle\omega\rangle}\Bigl((r'-r_+)^{-\alpha_\ell/\kappa_+}+(r_c-r')^{-\alpha_\ell/\kappa_c}\Bigr)\in L^1_{r'}(r_+,r_c),\tag{5.5}$$
since $\alpha_\ell<\gamma_1<\min(\kappa_+,\kappa_c)$. Thus $\widehat\phi(\omega,r)$ continues holomorphically to $\mathrm{Im}\,\omega\ge-\alpha_\ell$ with $\|\widehat\phi(\omega,\cdot)\|_{L^\infty([r_+,r_c])}\le C\langle\omega\rangle^{-1}\|\widehat F(\omega,\cdot)\|_{L^\infty([r_+,r_c])}$, and takes a finite limit $\widehat\phi(\omega,r_+)$ at $\mathcal H_+$.

To propagate across $\mathcal H_+$ into $[r_1,r_+]$, let $v_{\mathrm{in}}(r,\omega)$ be the unique Frobenius root-$0$ solution of $\widehat L_\ell(\omega)v=0$ at $r_+$ with $v_{\mathrm{in}}(r_+,\omega)=1$ (holomorphic on $\mathrm{Im}\,\omega>-\kappa_+$ since the Frobenius denominator $n(n-i\omega/\kappa_+)$ never vanishes for $n\ge1$, and uniformly bounded on $[r_1,r_+]$ by the same Volterra bound on $(-\infty,x_1]$), and let $K_{\mathrm{int}}(x,y;\omega)$ be the interior Cauchy kernel solving $(\partial_x^2+\omega^2-V)K_{\mathrm{int}}=0$ with $K_{\mathrm{int}}(y,y)=0$, $\partial_x K_{\mathrm{int}}(y,y)=1$. Solving its Volterra equation $K_{\mathrm{int}}(x,y;\omega)=\frac{\sin(\omega(x-y))}{\omega}+\int_y^x\frac{\sin(\omega(x-z))}{\omega}V(z)K_{\mathrm{int}}(z,y;\omega)\,dz$ by Gronwall on $y\le x\le x_1$ (using $|\sin(\omega s)/\omega|\le e^{|\mathrm{Im}\,\omega|s}/|\omega|$ for $|\omega|\ge1$ and $\le s e^{|\mathrm{Im}\,\omega|s}$ for $|\omega|\le1$) gives $|K_{\mathrm{int}}(x,y;\omega)|\le C\langle\omega\rangle^{-1}(1+x_1-y)e^{|\mathrm{Im}\,\omega|(x-y)}$. Transforming $u_{\mathrm{int}}(x,\omega)=\widehat\phi(\omega,r_+)e^{-i\omega T}v_{\mathrm{in}}+\int_{-\infty}^x K_{\mathrm{int}}(x,y;\omega)f e^{-i\omega T}\widehat F\,dy$ (unique for $\mathrm{Im}\,\omega>C_0$ since both sides agree up to $O(e^{(\mathrm{Im}\,\omega+2\kappa_+)x})=o(e^{(\mathrm{Im}\,\omega)x})$ as $x\to-\infty$) back to $r\in[r_1,r_+)$ yields
$$\widehat\phi(\omega,r)=\widehat\phi(\omega,r_+)v_{\mathrm{in}}(r,\omega)+\int_{r_+}^r e^{i\omega(T(r)-T(r'))}K_{\mathrm{int}}\bigl(x_{\mathrm{int}}(r),x_{\mathrm{int}}(r');\omega\bigr)\widehat F(\omega,r')\,dr'.\tag{5.6}$$
Because $|e^{i\omega(T(r)-T(r'))}|e^{|\mathrm{Im}\,\omega|(x-y)}$ is bounded by $C$ for $\mathrm{Im}\,\omega\ge0$ and by $C(r_1)(r_+-r')^{-\alpha_\ell/\kappa_+}$ for $\mathrm{Im}\,\omega\in[-\alpha_\ell,0]$, the integral in (5.6) is absolutely convergent and holomorphic on $\mathrm{Im}\,\omega\ge-\alpha_\ell$, extending the bound $\|\widehat\phi(\omega,\cdot)\|_{L^\infty([r_1,r_c])}\le C(r_1)\langle\omega\rangle^{-1}\|\widehat F(\omega,\cdot)\|_{L^\infty([r_1,r_c])}$ into the interior.

For $r$-derivatives on $[r_1,r_c]$, differentiating (5.3) $k-1$ times ($k\ge1$) puts $w_k:=\partial_r^k\widehat\phi$ in the form $f w_k'+(kf'-2i\omega fT')w_k=H_{k-1}$, where $H_{k-1}$ is linear in $\partial_r^j\widehat F$ ($j<k$) and $\partial_r^j\widehat\phi$ ($j<k$) with coefficients polynomial of degree $\le2$ in $\omega$. Using the exact integrating factor $f(r)^k e^{-2i\omega T(r)}$ (which vanishes at $r_+$ and $r_c$ since $k+\mathrm{Im}\,\omega/\kappa_{\{+,c\}}\ge1-\alpha_\ell/\min(\kappa_+,\kappa_c)>0$), the identities
$$\partial_r^k\widehat\phi(\omega,r)=\frac{1}{f(r)^k e^{-2i\omega T(r)}}\int_{r_+}^r f(r')^{k-1}e^{-2i\omega T(r')}H_{k-1}(\omega,r')\,dr'$$
on $[r_1,r_{\mathrm{mid}}]$ (and symmetrically $\int_{r_c}^r$ on $[r_{\mathrm{mid}},r_c]$), valid for $\mathrm{Im}\,\omega>C_0$ where $\widehat\phi(\omega,\cdot)\in C^\infty(X_1)$, continue analytically to $\mathrm{Im}\,\omega\ge-\alpha_\ell$. Since for $\tau:=\mathrm{Im}\,\omega\in[-\alpha_\ell,C_1]$ the weight $|f(r')^{k-1}e^{-2i\omega T(r')}|\asymp|r'-r_+|^{k-1+\tau/\kappa_+}$ integrates to $|r-r_+|^{k+\tau/\kappa_+}/(k+\tau/\kappa_+)$ matching $|f(r)^k e^{-2i\omega T(r)}|$ (and symmetrically near $r_c$), induction on $k$ yields $\|\widehat\phi(\omega,\cdot)\|_{C^k([r_1,r_c])}\le C_k(r_1)\langle\omega\rangle^{2k}\|\widehat F(\omega,\cdot)\|_{C^{k-1}([r_1,r_c])}$ uniformly on $\mathrm{Im}\,\omega\in[-\alpha_\ell,C_1]$. Combining this with the rapid decay of $\widehat F$ allows shifting the inverse Fourier-Laplace contour from $\mathrm{Im}\,\omega=C_1$ to $\mathrm{Im}\,\omega=-\alpha_\ell$, yielding weighted decay of all derivatives across both horizons and into the interior up to $\{r=r_1\}$:
$$\sup_{r\in[r_1,r_c]}\bigl|\partial_{t_*}^j\partial_r^k\phi(t_*,r)\bigr|\le C_{j,k}(r_1)\,e^{-\alpha_\ell t_*}\qquad(t_*\ge T_0+1,\;j,k\ge0).\tag{5.7}$$

**Step 3: propagation from $\{r=r_1\}$ up to and including the Cauchy horizon.** Let $p=(u_p,r_-,\theta_p,\varphi_p)$ be any point of the Cauchy horizon $\mathcal{CH}_R^+\cap\partial D^+(\Sigma)$ in regular outgoing coordinates $(u,r,\theta,\varphi)$ ($u=t-x_{\mathrm{int}}$, $v=u+2x_{\mathrm{int}}$). Choose $r_1\in(r_\Sigma,r_+)$ so that $\Sigma$ meets $\{r=r_1\}$ at $v_\Sigma(r_1)=u_\Sigma(r_1)+2x_{\mathrm{int}}(r_1)$ with $u_\Sigma(r_1)<u_p$. By (5.7) (since $v=t_*+\gamma_0(r_1-r_+)$ on $\{r=r_1\}$) and smoothness of $\phi$ on the compact segment between $\Sigma$ and $t_*=T_0+1$, $|\partial_v^j\partial_r^k\phi(v,r_1)|\le C'_{j,k}e^{-\alpha_\ell v}$ for all $v\ge v_\Sigma(r_1)$. Choose $\varepsilon>0$ with $u_\Sigma(r_1)+2\varepsilon<u_p$, let $\eta(v)\in C^\infty(\mathbb R)$ vanish for $v\le v_\Sigma(r_1)+\varepsilon$ and equal $1$ for $v\ge v_\Sigma(r_1)+2\varepsilon$, and let $\psi_1(v,r)$ solve $2\partial_v\partial_r\psi_1+\partial_r(f\partial_r\psi_1)-\mathcal V\psi_1=0$ on $\mathbb R_v\times(r_-,r_1]$ with Cauchy data $(\eta\phi,\eta\partial_r\phi)$ on the spacelike slice $\{r=r_1\}$. Every past-directed causal curve in $(r_-,r_1]$ from a small neighborhood $U$ of $p$ with $u>u_\Sigma(r_1)+2\varepsilon$ has non-decreasing $u$, hence meets $\{r=r_1\}$ at $v=u+2x_{\mathrm{int}}(r_1)>v_\Sigma(r_1)+2\varepsilon$ where $\eta\equiv1$; by finite speed of propagation, $\psi_1\equiv\phi$ on $U\cap\{r>r_-\}$.

Fix $\alpha\in(\frac{3}{5}\kappa_-,\alpha_\ell)$ (so $\beta:=\alpha/\kappa_-\in(\frac{3}{5},1)$). The Fourier-Laplace transforms $d_0(\omega),d_1(\omega)$ in $v$ of the Cauchy data on $\{r=r_1\}$ are holomorphic on $\mathrm{Im}\,\omega>-\alpha_\ell$ and Schwartz along $\mathrm{Im}\,\omega=-\alpha$. On $[x_1,\infty)$ ($x=x_{\mathrm{int}}(r)$), $u_{\mathrm{in}}(\omega,x):=e^{-i\omega x}\widehat\psi_1(\omega,r)$ solves $(\partial_x^2+\omega^2-V)u_{\mathrm{in}}=0$ with $|V(r(x))|\le Ce^{-2\kappa_- x}$. Since $0<\alpha<\kappa_-$ and $|\omega|\ge\alpha>0$ on $\mathrm{Im}\,\omega=-\alpha$, Volterra iteration from $+\infty$ constructs exact Jost solutions $g_\pm(x,\omega)=e^{\pm i\omega x}m_\pm(x,\omega)$ with Wronskian $2i\omega$ and $h_1(r,\omega):=m_+(x,\omega)$, $h_2(r,\omega):=m_-(x,\omega)$ uniformly bounded on $[r_-,r_1]$. Because $f h_1''+(f'+2i\omega)h_1'=\mathcal V h_1$ and $f h_2''+(f'-2i\omega)h_2'=\mathcal V h_2$, the integrating factors $f^k e^{\pm 2i\omega x}$ (with $|f^k e^{\pm 2i\omega x}|\asymp(r-r_-)^{k\mp\beta}\to0$ as $r\to r_-^+$ for $k\ge1$ since $\beta<1$) yield uniform $C^2([r_-,r_1])$ bounds on $h_1(\cdot,\omega)$ and $h_2(\cdot,\omega)$ along $\mathrm{Im}\,\omega=-\alpha$. Writing $u_{\mathrm{in}}(\omega,x)=A(\omega)g_+(x,\omega)+B(\omega)g_-(x,\omega)$ with $A(\omega),B(\omega)$ Schwartz on $\mathrm{Im}\,\omega=-\alpha$ (by matching at $x_1$) and inverting in $(u,r)$ via $v=u+2x$ and (5.1) ($x=-\frac{1}{2\kappa_-}\ln y+h_-(r)$, $y:=r-r_->0$) gives
$$\psi_1(u,r)=\frac{1}{2\pi}\int_{\mathrm{Im}\,\omega=-\alpha}e^{-i\omega u}\Bigl[A(\omega)h_1(r,\omega)+B(\omega)e^{-2i\omega h_-(r)}h_2(r,\omega)\,y^{\beta+i\sigma/\kappa_-}\Bigr]\,d\omega,\tag{5.8}$$
where $\sigma=\mathrm{Re}\,\omega$. The first term is $C^\infty$ up to $r=r_-$. For the second term, put $\theta:=\frac{1}{10}<\beta-\frac{1}{2}$. For $g_\sigma(y):=y^{\beta-1+i\sigma/\kappa_-}$ on $(0,\delta)$, substituting $y_2=ty_1$ in the Slobodeckij seminorm gives
$$\int_0^\delta\int_0^{y_1}\frac{|g_\sigma(y_1)-g_\sigma(y_2)|^2}{(y_1-y_2)^{1+2\theta}}\,dy_2\,dy_1=\int_0^\delta y_1^{2\beta-2-2\theta}\,dy_1\int_0^1\frac{|1-t^{\beta-1+i\sigma/\kappa_-}|^2}{(1-t)^{1+2\theta}}\,dt\le C\langle\sigma\rangle^2,$$
since $2\beta-2-2\theta>-1$, $2\beta-2>-1$, and $1-2\theta>0$. Hence $\|y^{\beta+i\sigma/\kappa_-}\|_{H^{11/10}((0,\delta))}\le C\langle\sigma\rangle^2$, and since $B(\omega)$ is Schwartz and $e^{-2i\omega h_-(r)}h_2(r,\omega)$ has polynomially bounded $C^2([r_-,r_1])$ norm, (5.8) lies in $C^\infty(\mathbb R_u;H^{11/10}((r_-,r_1)))\subset H^{11/10}_{\mathrm{loc}}$ up to and including the Cauchy horizon (matching the threshold $H^{1/2+\alpha_\ell/\kappa_--\varepsilon}_{\mathrm{loc}}$ of [HV, Proposition 2.17, Theorem 2.24, Sections 2.6-2.7]). Multiplying by $Y_{\ell m}\in C^\infty(S^2)$ and summing over finitely many $(\ell,m)$ puts $\Phi$ in $H^{11/10}_{\mathrm{loc}}\subset H^1_{\mathrm{loc}}$ up to and including the Cauchy horizon. $\square$

*Proof of Corollary \ref{cor.blow}.* Let $\Sigma$ be a spacelike hypersurface crossing the event and cosmological horizons, continued inside the black hole far enough that a neighbourhood $K$ of the given point $p$ of the Cauchy horizon, intersected with $\{r>r_-\}$, lies in its future domain of dependence. Let $E$ be the Fréchet space of smooth data on $\Sigma$ at $\ell=2$, and let $E_1\subset E$ be the set of data whose solution is in $H^1(K\cap\{r>r_-\})$. It is a linear subspace.

It is proper. Choose $m\in\{-2,\dots,2\}$ with $Y_{2m}(p)\neq0$. The mode of Theorem \ref{thm.mode} gives a solution $e^{-i\omega t}u(r)Y_{2m}$ which is smooth across the future event and cosmological horizons, so it has smooth data on $\Sigma$. Near $p$ it is $c_1\varphi_1+c_2(r-r_-)^{\beta}\varphi_2$ with $\varphi_1,\varphi_2$ smooth, $\varphi_2(p)\neq0$ and $c_2\neq0$. Its $r$ derivative at fixed $t-x$ contains $\beta c_2(r-r_-)^{\beta-1}\varphi_2$, whose square is not integrable since $2\beta-2<-1$. The other terms are of lower order, so the mode is not in $H^1$ near $p$.

It is meagre. For $N\in\mathbb N$ let $E_{1,N}$ be the set of data with $\|\Phi\|_{H^1(K\cap\{r>r_-\})}\leq N$. Exhausting $K\cap\{r>r_-\}$ by a countable increasing sequence of compact subsets $K_j\subset K\cap\{r>r_-\}$, on each $K_j$ the solution depends continuously on the data in $H^1$, and $\|\Phi\|_{H^1(K\cap\{r>r_-\})}=\sup_{j\ge 1}\|\Phi\|_{H^1(K_j)}$, so each $E_{1,N}$ is closed. If some $E_{1,N}$ had an interior point, the linear space $E_1$ would contain an open set and hence be all of $E$. So $E_1=\bigcup_NE_{1,N}$ is a countable union of closed sets with empty interior.

It is Haar null in the sense of Christensen [Chr72]. $E_1$ is a Borel set. Let $e$ be the data of the mode above. For any $g\in E$ the line $\{g+se:s\in\mathbb R\}$ meets $E_1$ in at most one point, since two points would give $e\in E_1$. So Lebesgue measure on a segment in the direction $e$ gives measure zero to every translate of $E_1$. $\square$

Near any rotationally symmetric neighbourhood $K_{\mathrm{sym}}\times S^2$ of the Cauchy-horizon sphere containing $p$, the corollary extends to superpositions $\Phi=\sum_{\ell\ge 2}\Phi_\ell$ with all $\ell\geq2$ present, because the $L^2(S^2)$ spherical-harmonic projection onto $\ell=2$ commutes with $\partial_t,\partial_r$ and is bounded on $H^1(K_{\mathrm{sym}}\times S^2)$ (while $e$ itself already lies in the full smooth data space).

# Verification {#sec.verif}

**Interval arithmetic.** The two programs `cert_gravem_strip.c` and `cert_gravem_mode.c` are written in C99 and use no mathematical library. Every operation is carried out in binary64 with outward rounding, set by the instruction `ldmxcsr`. Square roots and exponentials are computed from the four operations with proved error bounds. Inputs and certified bounds are recorded as hexadecimal floating-point numbers where they enter the statement. The compiler flags are `-std=c99 -O2 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`.

**Audit.** The script `audit_opcodes.sh` disassembles both programs and finds no fused multiply-add, no hardware square root, no x87 instruction and no reference to the mathematical library, at `-O2` and at `-O0`. The logs of the `-O0` and `-O2` builds are byte-identical for both programs.

**Printed decimals.** Each certified bound is printed as a hexadecimal number and as a decimal. The decimal is read back and, if needed, moved outward in its last digit until it lies on the safe side of the binary64 value. The script `audit_bounds.py` repeats this comparison in exact rational arithmetic for all 348 decimals of the two logs, and compares the bounds stated in this paper with the certified values.

**Controls.** The script `sabotage.py` puts one fault at a time into a copy of a program and runs the faulty and the unchanged program on the same input. In all 22 cases the unchanged program passes and the faulty one fails, and it fails exactly at the checks named for that fault (one check in 21 cases, two in one case).

**Independent checks.** These are floating-point checks, no part of the proof. The script `boundary_scan.py` makes 2720 checks of the hypotheses and conclusions of the numbered statements, at points on and next to the edges of their ranges, and finds no counterexample. For the strip, `check_strip_mpmath.py` computes modes at 30 digits by a different method, collocation followed by a refinement on the exact Wronskian. At three random points of box $A$ and $\ell=2,\dots,8$ it finds 45 modes, all far below the strip; the least damped has $\beta=2.459$. This check finds modes and does not exclude them. For the slow modes, `check_mpmath.py` recomputes $\beta$ and $W_{\mathrm{CH}}$ from power series at 24 random points for both fields; all 24 values lie inside the certified brackets, with $W_{\mathrm{CH}}$ above the certified bound. For instance at $r_-=0.2999993$, $r_c=9.5000106$ the mode of $q_2$ has $\beta=0.07705618$.

The proof is not formalised in a proof assistant. Mathlib at present has neither the microlocal analysis behind [HV] nor a verified integrator of the kind used here.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/rnds-grav-em-scc (DOI: 10.5281/zenodo.25643737). All programs, the expected logs and a file `SHA256SUMS` are in the folder `code/` of the paper; the records of the audit of decimals, the controls and the scan are in `results/`. The strip takes about one minute with two threads (`replay_strip.sh O2 2`), the slow modes also about one minute (`replay_mode.sh O2 2`). SHA-256 of the two certificate programs:

```text
code/cert_gravem_strip.c:
6b283e13abb2c268b716321e2cc473c51dae0609efb34c7a3925ec6fb8f92295
code/cert_gravem_mode.c:
4cd17fc9f52000420b35b2514e0544191e4e6afa1053b9039a603affa8ed50cf
```

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.references .unnumbered}

[CCDHJ] V. Cardoso, J. L. Costa, K. Destounis, P. Hintz, A. Jansen, *Quasinormal modes and strong cosmic censorship*, Phys. Rev. Lett. 120 (2018), 031103, [arXiv:1711.10502](https://arxiv.org/abs/1711.10502).

[Cha] S. Chandrasekhar, *The Mathematical Theory of Black Holes*, Oxford University Press, 1983.

[Chr] D. Christodoulou, *The formation of black holes in general relativity*, EMS Monographs in Mathematics, European Mathematical Society, Zürich (2009), [arXiv:0805.3880](https://arxiv.org/abs/0805.3880).

[Chr72] J. P. R. Christensen, *On sets of Haar measure zero in abelian Polish groups*, Israel J. Math. 13 (1972), 255-260, <https://doi.org/10.1007/BF02762799>.

[DRS] O. J. C. Dias, H. S. Reall, J. E. Santos, *Strong cosmic censorship: taking the rough with the smooth*, J. High Energy Phys. 2018, no. 10, 001, [arXiv:1808.02895](https://arxiv.org/abs/1808.02895).

[DSR] M. Dafermos, Y. Shlapentokh-Rothman, *Rough initial data and the strength of the blue-shift instability on cosmological black holes with $\Lambda>0$*, Class. Quantum Grav. 35 (2018), 195010, [arXiv:1805.08764](https://arxiv.org/abs/1805.08764).

[G] D. Garman, *Exact coupled gravito-electromagnetic ($\Phi_\pm$) purely damped quasinormal modes and strong cosmic censorship on Reissner-Nordström-de Sitter black holes*, with accompanying archive, Zenodo (2026), <https://doi.org/10.5281/zenodo.24699726>.

[HV] P. Hintz, A. Vasy, *Analysis of linear waves near the Cauchy horizon of cosmological black holes*, J. Math. Phys. 58 (2017), 081509, [arXiv:1512.08004](https://arxiv.org/abs/1512.08004).

[KI] H. Kodama, A. Ishibashi, *Master equations for perturbations of generalised static black holes with charge in higher dimensions*, Prog. Theor. Phys. 111 (2004), 29-73, [arXiv:hep-th/0308128](https://arxiv.org/abs/hep-th/0308128).

[LZCCN] R. Luna, M. Zilhão, V. Cardoso, J. L. Costa, J. Natário, *Strong cosmic censorship: the nonlinear story*, Phys. Rev. D 99 (2019), 064014, [arXiv:1810.00886](https://arxiv.org/abs/1810.00886).

[MM] F. Mellor, I. Moss, *Stability of black holes in de Sitter space*, Phys. Rev. D 41 (1990), 403-409, <https://doi.org/10.1103/PhysRevD.41.403>.

[N] Neko2333OWO, *A certified spectral gap and the failure of strong cosmic censorship for linear waves on an explicit Reissner-Nordström-de Sitter black hole*, Zenodo (2026), <https://doi.org/10.5281/zenodo.24285821>.

[P] M. Perreault, *A quasinormal-mode free strip and linear scalar strong cosmic censorship on an open family of Reissner-Nordström-de Sitter black holes*, 2026, <https://doi.org/10.5281/zenodo.25582453>.

[SBZ] A. Sá Barreto, M. Zworski, *Distribution of resonances for spherical black holes*, Math. Res. Lett. 4 (1997), 103-121, <https://doi.org/10.4310/MRL.1997.v4.n1.a10>.

[Va13] A. Vasy, *Microlocal analysis of asymptotically hyperbolic and Kerr-de Sitter spaces (with an appendix by Semyon Dyatlov)*, Invent. Math. 194 (2013), 381-513, [arXiv:1012.4391](https://arxiv.org/1012.4391).
