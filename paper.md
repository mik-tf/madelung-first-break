---
title: "Where the $n+l$ rule breaks in the Thomas-Fermi atom: certified zero-energy thresholds, Madelung order through $n+l=10$, and the first overlap at $n+l=11$"
description: "In the Thomas-Fermi model of a heavy atom, we prove with interval arithmetic that the subshells with n+l up to 10 start to fill in exactly the Madelung order. The first break is a single swap, 7h before 11s, near Z = 310, and it holds in the model only, not for real atoms."
author: "Michaël Perreault"
date: "2026-12-20"
format: "article"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Where the n+l rule breaks in the Thomas-Fermi atom"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** In the Demkov-Ostrovsky (Tietz [Tie55]) field, one-electron levels with equal $N=n+l$ reach zero energy together [Per26a, Per26b]. Here we study the pure Thomas-Fermi (TF) field [Tho27, Fer27], where zero energy marks the onset of subshell filling. Theorem A proves that the zero-energy thresholds of all 30 levels with $N\le10$ follow the exact Madelung order. Theorem B proves that the first break is the single transposition $7h$ ($N=12$) before $11s$ ($N=11$) near $Z=310$, and that this inversion is unique below $8g$. Both proofs use 640-bit interval arithmetic, validated Taylor integration, Sturm comparison, and an explicit $144/s^3$ tail lemma, providing a certified finite-$Z$ answer inside the leading-order one-body TF mean field [BFHS25]. A 240-level double-precision table through $N=30$ shows overlaps for all $11\le N\le29$, matching a semiclassical law ($\beta=1.032$, Derivation E2) and the Tietz-to-TF path ($N=11$ to $16$). Fermi-Amaldi $(Z-1)/Z$ rescaling [FA34] preserves the orderings numerically, whereas $-1/r$ tails reorder levels from $N=3$ to $7$; the results apply strictly to the pure TF model rather than real atoms, with subshell capacities as input. A companion Lean 4 development verifies the finite bracket logic of Theorems A and B with the analytic operator properties entered as named hypotheses.

**Keywords.** Madelung rule; Thomas-Fermi equation; zero-energy threshold; interval arithmetic; Sturm comparison; computer-assisted proof.

*Version 1.3, 2026-12-20. DOI: https://doi.org/10.5281/zenodo.24542256 (concept DOI).*

```{=latex}
\begingroup\small
This work is licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/. The accompanying code is MIT-licensed.
\par\endgroup
```

```{=latex}
\newtheorem{proposition}{Proposition}
\floatplacement{figure}{H}
```

# Introduction {#sec.intro}

The Madelung rule says that subshells fill in order of increasing $N=n+l$, and that subshells with equal $N$ fill in order of increasing $n$. We ask a precise question. In the Thomas-Fermi (TF) model of the neutral atom [Tho27, Fer27], in what order do the subshells start to fill, and where does the $n+l$ rule first fail?

The two earlier papers of this series treat the model of Demkov and Ostrovsky [DO71, DO72], in which every group of fixed $N$ is exactly degenerate. Our four-sphere paper [Per26a] identifies that model with the round four-sphere. Our tie-break paper [Per26b] shows that a convex perturbation of it lifts the degeneracy with lower $n$ first. Neither paper says what happens between groups. For a field far from the sphere the groups are no longer exactly flat, and one expects that for large $N$ a group reaches into the next. The question is where.

Bjerg, Fournais, Hearnshaw and Solovej [BFHS25] prove that for the non-relativistic many-body atom the large-$Z$ limit of the angular momentum distribution of the electrons is a density $\kappa$ built from the Thomas-Fermi potential, and that it differs from the density $\kappa_M$ the Madelung rule gives. Their result is a statement about the limit $Z\to\infty$. It shows that the rule must fail for some large atoms. It does not say for which $Z$, for which pair of subshells, or by how much. Their last paragraph leaves open how large atoms need to be before the rule no longer applies. We take up the "how large" question inside the pure Thomas-Fermi zero-energy model, the leading-order large-$Z$ mean field in which their density $\kappa$ lives. This is a one-body model, simpler than their many-body setting and concrete enough to give numbers. Our answer is an answer inside that model only (see "What we do not claim").

**What we prove.** Write $G(n,l)$ for the zero-energy threshold of the level $(n,l)$ (Section 2). We prove the following; the certified enclosures are produced by the code in the archive (Code and data availability).

- The thresholds of all 30 levels with $N\le 10$ are in exactly the Madelung order (Theorem A).
- No group with $N\le 10$ overlaps the next, and the first break of the $n+l$ rule is the transposition of $11s$ and $7h$, near $Z=310$ (Theorem B).
- Two structural lemmas that make the certificate work: a tail lemma for the $144/s^3$ asymptote of the TF function (Lemma 2) and a monotonicity lemma in the number $n_r$ of radial nodes and in $l$ (Lemma 4).

**What is known and what is new.** The first appearance of each angular momentum $l$ in a Thomas-Fermi (TF) atom follows, to leading order, $Z_{\rm first}(l)\approx 0.1564\,(2l+1)^3$ (Derivation E2). The closed form $Z_{\rm first}(l)=\tfrac16(2l+1)^3$ and the filling of the $(n+l)$ groups between $(n+l)^3/6$ and $(n+l+1)^3/6$ were derived in the Tietz-type approximation [Tie55] to the TF field by Klechkovskii [Kle62], and the same leading law is used by Abrahamson [Abr71], who gives $Z=1,5,21,58$ for $l=0$ to 3 and $122,222,367$ for $l=4,5,6$. Wong [Won79] gives a theoretical justification of Madelung's rule. Kitagawara and Barut [KB83] (and a modified Demkov-Ostrovsky model [KB84]) and Ostrovsky [Ost81, Ost01, Ost03] study the Demkov-Ostrovsky model and its symmetry, which is the model of our papers [Per26a, Per26b] and not a computation in the exact TF field. Belokolos [Bel17] notes that the exact TF field yields only an approximation to the $n+l$ rule, and [BFHS25] prove that for large $Z$ the angular momentum distribution of the TF atom differs from Madelung's.

Bjerg and Solovej [BS24] study the Schrödinger operators of large neutral atoms with the Thomas-Fermi mean-field potential and prove that, along any sequence of nuclear charges tending to infinity, they converge in the strong resolvent sense exactly when a universal constant times $Z^{1/3}$ converges modulo 1, which they read as a periodicity of large atoms. Their result concerns the limit $Z\to\infty$ and, by its abstract, gives no thresholds at finite $Z$; ours are certified thresholds at finite $Z$ of the one-body zero-energy operator with the TF field. Latter [Lat55] solved the Schrödinger equation in the TF and TF-Dirac [Dir30] potentials for the levels $1s$ to $7d$, with a potential modified to have the asymptotics of a unit charge; Senatore and March [SM85] give WKB eigenvalues in the TF potential at large $Z$, and ten Hoor [tH86] studies first-appearance values of subshells in TF theory. The Abrahamson values are $\lceil(2l+1)^3/6\rceil$ (his abstract gives the formula $Z_1(l)>(2l+1)^3/6$); for $l=4,5,6$ they lie 9, 7 and 5 percent below our certified first $g$, $h$ and $i$ ($134.29$, $238.28$, $385.49$), so they are not exact-field thresholds. Latter [Lat55] stops at $7d$, and Abrahamson [Abr71] and ten Hoor [tH86] give first appearances per $l$, not per subshell, so by their abstracts the tables of these three works do not reach the pair $7h$ and $11s$. Liverts and Nevo Dinur [LND12] study zero-energy coupling thresholds of the potentials $-\beta e^{-r}r^{\gamma}$ and find levels that reorder or appear together as $\gamma$ or $\beta$ varies, a related threshold-order study that does not treat the TF field. We did not see the tables of [Lat55, Abr71, SM85, tH86], and they may contain numbers close to ours. Numbers for the lowest levels, for the first $g$, $h$ and $i$ subshells, and the leading-order law may therefore already exist, and our values for them should be read as a certified, higher-precision version, not as first values.

The paper establishes three certified results in the exact pure TF field: (a) interval-arithmetic brackets for the zero-energy thresholds of all 42 subshells with $n+l\le 12$ (Table C); (b) a proof that groups 1 to 10 do not overlap their successors and that $G(7h)<G(11s)$ (Theorem B(i) and (ii)); and (c) uniqueness of the inversion $(11s,7h)$ among all levels below $8g$ (Theorem B(iii)), locating the first break between $Z=309$ and $Z=313$. Because [Lat55, Abr71, SM85, tH86] were read from abstracts and reference lists only, raw numerical values for lower levels may already appear in those tables; the contribution here is the certified enclosure and uniqueness proof, complementing the asymptotic results of [BFHS25] and [Bel17].

**What we do not claim.** The theorems are about the pure TF zero-energy model: the one-body operator with the field given by the Thomas-Fermi function $\varphi_{\rm TF}$ (Section 2), in which a threshold is the coupling at which a level reaches zero energy. This is a leading-order, neutral, non-relativistic mean field, not a self-consistent atom: filling every negative level does not give $Z$ electrons. A value such as $Z=310$ is far beyond any physical atom. We make no claim about real atoms or about corrected mean fields (exchange, Scott and relativistic terms, or the $-1/r$ tail of Latter [Lat55]). The decisive margins are small, 0.8 percent in the coupling between $7h$ and $11s$ and $4.4\times10^{-3}$ between groups 10 and 11, and we claim no robustness of them under such corrections: Remark I shows numerically that fields with a $-1/r$ tail reorder levels at much smaller $N$. We do not derive the subshell capacities $2(2l+1)$; the factor 2 and the factor $2l+1$ are put in by hand. Our statements are about the single function $\varphi_{\rm TF}$.

**Roadmap.** Section 2 sets up the problem. Section 3 describes the certificate method. Section 4 states the lemmas and theorems and proves them by pointing to the certificates. After Theorem B, Section 4 gives the table to $N\le 30$ (Propositions D and E), the semiclassical spread and gap law and its relation to the density $\kappa$ of [BFHS25] (Derivation E2), the path from the Tietz field (Proposition F) and the comparison with tabulated ground states (Proposition G). Remark I, at the end of Section 4, reports the numerical test of how specific the orderings are to the pure TF field.

# Setup {#sec.setup}

**The TF function.** Let $\varphi=\varphi_{\rm TF}$ solve
$$\varphi''(s)=\frac{\varphi(s)^{3/2}}{\sqrt s},\qquad \varphi(0)=1,\qquad \varphi(s)\to 0\ (s\to\infty).$$
It is positive, decreasing and convex. Its initial slope is $\varphi'(0)=B^*=-1.588071\ldots$, and for large $s$ it is bounded by the exact solution $\psi(s)=144/s^3$ of the same equation. The next term of the large-$s$ expansion is the Coulson-March correction [CM50].

**The zero-energy problem.** In the scaled variable $s$ the radial equation at energy zero for angular momentum $l$ and coupling $G>0$ is
$$u''(s)=\Bigl[\frac{L}{s^2}-\frac{G\,\varphi(s)}{s}\Bigr]u(s),\qquad L=l(l+1),\tag{2.1}$$
with $u$ regular at $s=0$. Let $\nu_l(G)$ be the number of zeros of the regular solution on $(0,\infty)$. By Sturm theory $\nu_l(G)$ is non-decreasing in $G$. The zero-energy threshold of the level $(n,l)$, with $n_r=n-l-1$ the number of radial nodes, is
$$G(n,l)=\inf\{G:\ \nu_l(G)\ge n-l\}.$$

**The model, and why a threshold is a first filling.** What is computed is the coupling at which the scaled one-body operator of (2.1) (the radial form of $-\Delta-Z\varphi_{\rm TF}(r/r_{\rm TF})/r$ with the TF length $r_{\rm TF}=\zeta_{\rm TF}\,a_0Z^{-1/3}$, $\zeta_{\rm TF}=\tfrac12(3\pi/4)^{2/3}=0.885341\ldots$ [Mar83], where $a_0=2$ in the units $\hbar^2/2m=e^2=1$ of this operator) acquires its $(n_r+1)$-th negative level of angular momentum $l$. This is the one-electron model of the central-field treatments of Fermi [Fer27], Latter [Lat55] and Abrahamson [Abr71], but it is not a self-consistent atom: filling every negative level does not give $Z$ electrons. The notion of a zero-energy threshold is specific to the pure TF field, whose function $\varphi_{\rm TF}$ decays like $144/s^3$, so that the potential term $G\varphi_{\rm TF}(s)/s$ decays like $s^{-4}$ and each $l$ has finitely many bound levels. With the $-1/r$ tail of the Latter correction [Lat55], every $l$ has infinitely many bound levels and zero energy is no longer a threshold (Remark I). In the neutral TF atom the chemical potential is zero. A level with negative energy is occupied, so a level whose energy reaches zero as the coupling grows is a subshell that starts to fill. The coupling $G$ grows with the atomic number as
$$G=2\,(0.885341\ldots)\,Z^{2/3}=1.770682\ldots\,Z^{2/3},$$
where $0.885341\ldots=\tfrac12(3\pi/4)^{2/3}$ is the constant $\zeta_{\rm TF}$ of the TF length, so that $r_{\rm TF}=2\zeta_{\rm TF}\,Z^{-1/3}$ and $G=Z\,r_{\rm TF}$. So $Z_{\rm first}(n,l)=\bigl(G(n,l)/1.770682\ldots\bigr)^{3/2}$, and the order of the thresholds is the order in which subshells start to fill. This is a statement inside the model.

**The Bessel tail match.** For $s$ large, $\varphi\approx 144/s^3$ and (2.1) becomes, with $x=1/s$ and $u=s\,v$, a Bessel equation of index $l+\tfrac12$ in $12\sqrt G\,x$. The two solutions are $u=s^{1/2}J_{\pm(l+1/2)}(12\sqrt G/s)$, with $J_{-(l+1/2)}\sim x^{-(l+1/2)}$ giving $s^{l+1}$ and $J_{l+1/2}\sim x^{l+1/2}$ giving $s^{-l}$ as $x=12\sqrt G/s\to0$. The solution that is regular at $0$ therefore behaves as $u\approx b\,s^{l+1}+\omega\,s^{-l}$ at infinity. The threshold is a root of the growing amplitude, $b(G)=0$; at such a root $u$ tends to a constant for $l=0$ (a zero-energy resonance) and decays like $s^{-l}$ for $l\ge1$.

```{=latex}
\renewcommand{\thelemma}{1}
\begin{lemma}[{threshold characterisation}]\label{lem:1}
```

Let $H_l(G)=-\frac{d^2}{ds^2}+\frac{L}{s^2}-\frac{G\varphi(s)}{s}$ on $L^2(0,\infty)$. For every $(n,l)$, with $n_r=n-l-1$:
(a) $\nu_l(G(n,l))=n-l-1$, and $\nu_l(G)\ge n-l$ for $G>G(n,l)$;
(b) $G(n,l)$ is the $(n-l)$-th positive root of $b(G)=0$;
(c) the $(n_r+1)$-th eigenvalue of $H_l(G)$ is negative if and only if $G>G(n,l)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: L1
label: PROVED
-->


*Proof of Lemma \ref{lem:1}.* The integer $\nu_l(G)$ is non-decreasing in $G$ and changes only when a zero enters from infinity, that is at a root of $b$ (variable phase approach, Calogero [Cal67]). At such a root the solution still has the zeros counted before the jump, since the new one is at infinity. With the definition of $G(n,l)$ this gives (a) and (b), provided every root of $b$ is simple, so that each root raises $\nu_l$ by exactly one. This holds: at a root, $\partial_G b\neq0$, because the Wronskian of $u$ with $\partial_G u$ gives $\partial_G b\propto\int_0^\infty\varphi\,u^2/s\,ds>0$, and the integral converges for the $144/s^3$ tail, also for $l=0$ at the resonance. For $G$ not a root of $b$, the number of negative eigenvalues of $H_l(G)$ equals $\nu_l(G)$ (Sturm oscillation theory for potentials that decay faster than $s^{-2}$, Reed and Simon [RS78]). So the $(n_r+1)$-th eigenvalue is negative if and only if $\nu_l(G)\ge n-l$, which by (a) holds if and only if $G>G(n,l)$. At $G=G(n,l)$ the level is at zero energy. $\square$

*Role of Lemma 1.* The certificate (Section 3, Theorems A and B, Lemma 4) uses only the definition of $G(n,l)$ and the monotonicity of $\nu_l$ in $G$. Lemma 1 is used for the physical reading of a threshold as a level reaching zero energy (this section and Corollary C).

# The certificate method {#sec.method}

We want to prove inequalities between thresholds, not to approximate them. So we bracket each threshold between two values $G_{\rm lo}<G_{\rm hi}$ using zero counts of (2.1), and every count is a validated computation. All arithmetic is interval arithmetic with outward rounding at 640 bits.

**Brackets from zero counts.** A bracket of a level is $[G_{\rm num}(1-\delta),\,G_{\rm num}(1+\delta)]$, where $G_{\rm num}$ is an estimate in double precision used only as the centre and $\delta$ is $10^{-3}$ or $10^{-4}$ (Section 4). Since $\nu_l$ is non-decreasing in $G$, the two conditions $\nu_l(G_{\rm lo})\le n-l-1$ and $\nu_l(G_{\rm hi})\ge n-l$ imply $G_{\rm lo}\le G(n,l)\le G_{\rm hi}$. The order test between two levels $A$ before $B$ is the strict inequality $G_{\rm hi}(A)<G_{\rm lo}(B)$.

**A sandwich for $\varphi$.** We do not know $\varphi$ exactly, so we enclose it. For the initial slope $B$, the solution $\varphi_B$ of the TF equation with $\varphi_B(0)=1$ is either driven to zero (then $B<B^*$) or turns upward (then $B>B^*$). The energy $E=\tfrac12\varphi'^2-\tfrac25\varphi^{5/2}/\sqrt s$ satisfies $E'=\tfrac15\varphi^{5/2}s^{-3/2}>0$, so $E>0$ with $\varphi'<0$ forces a zero. We take the slopes $B_0\mp 10^{-35}$ around the 40-digit value $B_0$ of $B^*$ and certify, by validated stepping, that one solution hits zero and the other turns up. This gives validated functions $\varphi_{\rm lo}<\varphi_{\rm TF}<\varphi_{\rm hi}$ for $s\le 1.451\times 10^{5}$ (Lemma 3, stated in Section 4).

**Validated Taylor steps.** Equation (2.1) and the TF equation are integrated together by Taylor series of order 50 with relative steps of 3 percent, with a Lagrange remainder on an a priori box obtained by a Gronwall estimate. A step is accepted only if the enclosure of $u$ is bounded away from zero, or if $u'$ has one sign and the end values have certified opposite signs. Otherwise the code stops. If a zero cannot be isolated, the step is refined to 1 percent, then 0.3 percent, with its own sandwich. In the shipped run of the overlap certificate the 1 percent step is used for four levels ($11s$, $9p$, $12s$, $7i$); the 0.3 percent step exists in the code but never ran.

```{=latex}
\renewcommand{\thelemma}{S}
\begin{lemma}[{start data}]\label{lem:S}
```

Let $s_0=(0.03)^2$ and let $\bar u$, $\underline u$ be the regular solutions of (2.1) with $\varphi$ replaced by $\bar\varphi=1$ and by $\underline\varphi=1-1.589\,s$, with Prüfer angles $\bar\theta,\underline\theta$ (the Prüfer angle is defined in the paragraph "Sturm comparison" below). Let $\theta$ be the angle of the regular solution $u$ for $\varphi_{\rm TF}$. Then (i) $\underline\varphi\le\varphi_{\rm TF}\le\bar\varphi$ on $[0,\infty)$; (ii) $\underline\theta\le\theta\le\bar\theta$ on $(0,s_0]$; (iii) $\bar u$ has no zero on $(0,s_0]$, so $u$ has none either.

```{=latex}
\end{lemma}
```

<!-- statement
id: LS
label: PROVED
-->


*Proof of Lemma \ref{lem:S}.* (i) $\varphi_{\rm TF}$ is decreasing with $\varphi(0)=1$, so $\varphi\le1$; it is convex, so $\varphi(s)\ge1+B^*s\ge1-1.589\,s$, because $B^*=-1.588071\ldots\ge-1.589$. (ii) Let $a,b$ be two of the three problems with $\varphi_a\ge\varphi_b$, so that $q_a=L/s^2-G\varphi_a/s\le q_b$. The Coulomb singularity does not change the leading behaviour: both regular solutions satisfy $u=s^{l+1}(1+o(1))$ and $u'=(l+1)s^l(1+o(1))$ at $0^+$. Hence $W=u_au_b'-u_a'u_b=\rho_a\rho_b\sin(\theta_a-\theta_b)$ is $o(s^{2l+1})$, so $W(0^+)=0$, and $W'=(q_b-q_a)u_au_b$ with $q_b-q_a=G(\varphi_a-\varphi_b)/s>0$ for $s>0$ (the TF equation gives $\varphi_{\rm TF}''>0$, so $\varphi_{\rm TF}$ is strictly decreasing and strictly convex and lies strictly between $\bar\varphi$ and $\underline\varphi$), so $W'>0$ while both solutions are positive, which holds on some $(0,s_1]$. So $W>0$ there, and both angles lie in $(0,\pi/2)$, which gives $\theta_a>\theta_b$ on $(0,s_1]$. Beyond $s_1$ the Prüfer equation has a right side that is non-decreasing in $\varphi$, and the comparison theorem for first-order equations carries the strict order to all $s>0$. Applied to $\bar\varphi\ge\varphi_{\rm TF}\ge\underline\varphi$ this is (ii). (iii) The power series of $\bar u$ and its explicit tail bound show $\bar u>0$ on $(0,s_0]$, so $\bar\theta<\pi$ there, hence $\theta<\pi$ by (ii), and $u$ has no zero. $\square$

In the code the angles at $s_0$ come from the Coulomb problems $u''=(L/s^2-G/s+\eta)u$ with $\eta=0$ (this is $\bar\varphi$, the larger angle, used for the lower bracket) and $\eta=1.589\,G$ (this is $\underline\varphi$, the smaller angle, used for the upper bracket), each as an entire power series with a tail bound.

**Upper bracket.** With the potential $\varphi_{\rm lo}$, which has fewer zeros than the true one, the code counts $n-l$ certified sign changes of $u$ before the end of the validated range. Hence $\nu_l(G_{\rm hi})\ge n-l$. The deciding zeros for all $l=0$ levels with $N\le12$ lie at $s\le 59769$, a factor 2.4 inside the validated range. Each finer sandwich has its own, slightly shorter range ($s\le1.433\times10^5$ at 1 percent), which the code enforces.

**Lower bracket and the tail lemma.** With the potential $\varphi_{\rm hi}$ the code counts exactly $k=n-l-1$ certified zeros on $(0,S]$, $S=4900$. Zeros after $S$ are excluded analytically.

```{=latex}
\renewcommand{\thelemma}{2}
\begin{lemma}[{tail lemma}]\label{lem:2}
```

Let $\psi(s)=144/s^3$. Then $\varphi\le\psi$ on $(0,\infty)$; in particular $\varphi(S)\le\psi(S)$ holds for every $S$. Let $Q(s)=L/s^2-G\varphi(s)/s$ and $w=u'/u$ at $S$. If $w(S)\ge a^*/S$, where $a^*$ is the lower root of $a^2-a=L-144\,G/S^2$ (the roots are real: $1+4(L-144G/S^2)\ge0$, true for every level used, since $576\,G<S^2$), then $u$ has no zero after $S$. The same holds for the solution $\tilde u$ of the comparison equation $\tilde u''=[L/s^2-G\psi/s]\tilde u$ on $[S,\infty)$ with $\tilde w(S)\ge a^*/S$; the Riccati part of the proof below is for this equation, to which the case of $\varphi$ reduces since $\varphi\le\psi$.

```{=latex}
\end{lemma}
```

<!-- statement
id: L2
label: PROVED
-->


*Proof of Lemma \ref{lem:2}.* The function $\psi$ solves the TF equation exactly. Put $d=\varphi-\psi$. Then $d''=(\varphi^{3/2}-\psi^{3/2})/\sqrt s$ has the sign of $d$. Suppose $d>0$ somewhere and take a component $(\alpha,\beta)$ of $\{d>0\}$. Since $d(0^+)=-\infty$, $\alpha>0$; on the component $d$ is convex with $d(\alpha)=0$. If $\beta<\infty$ then $d(\beta)=0$ and convexity gives $d\le 0$, a contradiction. If $\beta=\infty$ then $d\to 0$ at infinity, which a convex function that starts at $0$ and is positive cannot do. So $\varphi\le\psi$ on $(0,\infty)$. Then $Q\ge L/s^2-144G/s^4$ on $[S,\infty)$. The function $g=a^*/s$ satisfies $g'+g^2\le L/s^2-144G/s^4$ for $s\ge S$, so by Riccati comparison $w\ge g$ on $[S,\infty)$ as long as $w$ exists; since $g$ is finite, $w$ cannot tend to $-\infty$, so $u$ has no zero there. $\square$

As a consistency check of the enclosure, the code verifies $\varphi_{\rm hi}(S)\le\psi(S)$ at $S=4900$ (the ratio is $0.9814$). The check that matters is $w_{\rm hi}(S)>a^*/S$, made for every level.

**Sturm comparison.** The Prüfer angle $\theta$ of $u$ ($u=\rho\sin\theta$, $u'=\rho\cos\theta$) satisfies $\theta'=\cos^2\theta+(G\varphi/s-L/s^2)\sin^2\theta$. The right side is non-decreasing in $\varphi$ and non-increasing in $L$. The comparison starts at $s_0$, not at $0$: by Lemma S the true angle at $s_0$ lies between $\underline\theta(s_0)$ and $\bar\theta(s_0)$. For the lower bracket the code integrates from $\bar\theta(s_0)$ with $\varphi_{\rm hi}$, and for the upper bracket from $\underline\theta(s_0)$ with $\varphi_{\rm lo}$. Since a larger start angle and a larger $\varphi$ both give a larger angle, comparison on $[s_0,S]$ gives $\theta_{\rm true}\le\theta_{\rm hi}$ for the run at $G_{\rm lo}$ and $\theta_{\rm lo}\le\theta_{\rm true}$ for the run at $G_{\rm hi}$ (each bound is used only at its own coupling), so for the lower bracket $\theta_{\rm true}(S)\le\theta_{\rm hi}(S)<(k+1)\pi$. On $[S,\infty)$ let $\tilde\theta$ solve the Prüfer equation with $\varphi$ replaced by $\psi=144/s^3$ and $\tilde\theta(S)=\theta_{\rm hi}(S)$. Since $\varphi_{\rm TF}\le\psi$ there (Lemma 2) and $\theta_{\rm true}(S)\le\tilde\theta(S)$, comparison gives $\theta_{\rm true}\le\tilde\theta$ on $[S,\infty)$. By Lemma 2 applied to $\tilde\theta$, whose cotangent at $S$ is $w_{\rm hi}(S)\ge a^*/S$, $\tilde\theta$ never reaches $(k+1)\pi$. Hence the true solution has at most $k$ zeros on $(0,\infty)$, and $\nu_l(G_{\rm lo})\le k$.

**What is computer-checked and what is on paper.** Interval computations: the sandwich, the Taylor steps with remainders, the zero counts, the start data, the tail hypothesis, the Riccati criterion. On paper, with standard theorems: Lemma S (the Wronskian ordering at $0^+$), Sturm comparison of Prüfer angles, monotonicity of $\nu_l$ in $G$, $\varphi_{\rm TF}(\infty)=0$, and Lemma 1. The rigour rests on the outward rounding of the interval library. A cross-check with a second library was made with Arb ball arithmetic [Joh17] (python-flint, 400 bits, Taylor order 36), with new code that imports nothing from the first one. For nine levels ($7h$, $11s$, $8g$, $8h$, $7i$, $10p$, $2p$, $3d$, $5f$) it reproduces the sign and the zero count at both ends of the bracket. It checks the sandwich, the tail hypothesis $\varphi(S)<144/S^3$ at $S=4900$ (an interval enclosure of $\varphi$), and for each of the nine levels the zero count and sign at both ends; where a step has to be refined, as for $10p$, the refined run is the one that counts. The cross-check covers these nine levels, not the whole table. The brackets do not depend on the tabulated centres, which are only starting guesses.

**Where the computations ran.** The certificates use mpmath interval arithmetic at 640 bits; the tables, the semiclassical script and the numerical tests run in double precision; all runs are CPU-only Python, one process on one thread, with no GPU. The overlap certificate for $N\le 12$ (the 42 levels with $N\le12$ and the two group 13 levels $7i$, $8h$) took 6416 s, about 107 minutes, and the threshold certificate for $N\le 8$ took 2308 s. The table to $N=30$ in double precision, rerun for this version at low priority on one thread of a shared build host (Intel Xeon E5-2640 v2 at 2.00 GHz, Python 3.14.4, mpmath 1.3.0, numpy 2.5.5, scipy 1.18.1), took 13601 s, and a separate run of the $l=0$ levels 455 s; its converged values agree with the committed table in every printed digit, and its error columns differ by at most $3\times10^{-16}$. The two certificate logs do not record the machine or the library versions; the fast path of the run script was last run with Python 3.12.3, mpmath 1.2.1, numpy 1.26.4, scipy 1.11.4, sympy 1.12 and matplotlib 3.6.3. The code and the logs are in the code folder (Code and data availability); the semiclassical script (about 30 s) prints every number of Derivation E2.

# Results {#sec.results}

```{=latex}
\renewcommand{\thelemma}{3}
\begin{lemma}[{TF sandwich}]\label{lem:3}
```

Let $B_0$ be the 40-digit value of the initial slope used in the code, and $B_\mp=B_0\mp10^{-35}$. The solution with slope $B_-$ is certified to reach zero and the one with slope $B_+$ to turn upward, so $B_-<B^*<B_+$. The solutions $\varphi_{\rm lo},\varphi_{\rm hi}$ with these slopes satisfy $\varphi_{\rm lo}<\varphi_{\rm TF}<\varphi_{\rm hi}$ on $(0,1.451\times10^5]$.

```{=latex}
\end{lemma}
```

<!-- statement
id: L3
label: PROVED
certificate: code/tf_overlap_certificate_N12.log, code/tf_threshold_certificate_N8.log
-->


*Proof of Lemma \ref{lem:3}.* The first part is the energy argument of Section 3 with validated stepping. Since the right side $\varphi^{3/2}/\sqrt s$ is increasing in $\varphi$, solutions with equal initial value are ordered like their initial slopes while they are positive. $\square$

```{=latex}
\renewcommand{\thelemma}{4}
\begin{lemma}[{monotonicity in $n_r$ and $l$}]\label{lem:4}
```

Write $G(n_r,l)$ for $G(n,l)$ with $n=n_r+l+1$, so that $G(n_r,l)=\inf\{G>0:\ \nu_l(G)\ge n_r+1\}$. Then $G(n_r,l)\le G(n_r+1,l)$ and $G(n_r,l)\le G(n_r,l+1)$ for all $n_r,l\ge 0$. Hence $G(n_r',l')\le G(n_r,l)$ whenever $n_r'\le n_r$ and $l'\le l$.

```{=latex}
\end{lemma}
```

<!-- statement
id: L4
label: PROVED
-->


*Proof of Lemma \ref{lem:4}.* In $n_r$: $\nu_l(G)\ge n_r+2$ implies $\nu_l(G)\ge n_r+1$, so the set defining $G(n_r+1,l)$ lies inside the set defining $G(n_r,l)$, and its infimum is not smaller.

In $l$: fix $G$. Since $G\varphi(s)$ is bounded near $0$, the regular solution of (2.1) satisfies $u_l=s^{l+1}(1+o(1))$ and $u_l'=(l+1)s^l(1+o(1))$ as $s\to0^+$ [Cal67]. Let $\theta_l$ be its Prüfer angle ($u_l=\rho_l\sin\theta_l$, $u_l'=\rho_l\cos\theta_l$, $\rho_l>0$), taken in $(0,\pi/2)$ near $0$, so $\theta_l(0^+)=0$ and $\theta_l'=f_l(s,\theta_l)$ with $f_l(s,\theta)=\cos^2\theta+\bigl(G\varphi/s-l(l+1)/s^2\bigr)\sin^2\theta$. The equation is singular at $s=0$, so we first order the angles near $0$. The Wronskian $W=u_lu_{l+1}'-u_l'u_{l+1}=\rho_l\rho_{l+1}\sin(\theta_l-\theta_{l+1})$ satisfies $W'=2(l+1)\,u_lu_{l+1}/s^2$ and $W=O(s^{2l+2})\to0$. Choose $s_1>0$ such that $u_l,u_l',u_{l+1},u_{l+1}'>0$ on $(0,s_1]$. There $W(s)=\int_0^s 2(l+1)u_lu_{l+1}t^{-2}\,dt>0$, and both angles lie in $(0,\pi/2)$, so $\theta_{l+1}<\theta_l$ on $(0,s_1]$. On $[s_1,\infty)$, $f_l$ is continuous and Lipschitz in $\theta$ on compact $s$-intervals, and $f_{l+1}(s,\theta)=f_l(s,\theta)-\tfrac{2(l+1)}{s^2}\sin^2\theta\le f_l(s,\theta)$, so the comparison theorem for first-order equations gives $\theta_{l+1}(s)<\theta_l(s)$ for all $s>0$. At $\theta\in\pi\mathbb Z$ the equation gives $\theta'=1$, so each angle crosses every multiple of $\pi$ once and upward, and the number of zeros of $u_l$ on $(0,X]$ is $\lfloor\theta_l(X)/\pi\rfloor$. Hence the count for $l+1$ on $(0,X]$ is at most the count for $l$, for every $X$, and $\nu_{l+1}(G)\le \nu_l(G)$. So $\{G:\nu_{l+1}(G)\ge n_r+1\}\subseteq\{G:\nu_l(G)\ge n_r+1\}$ and $G(n_r,l+1)\ge G(n_r,l)$. The last claim follows by repeating the two unit steps. Only the definition of $G(n,l)$ in Section 2 is used: not Lemma 1, not the behaviour at infinity, and no continuity in a real $l$. $\square$

```{=latex}
\renewcommand{\thetheorem}{A}
\begin{theorem}[{Madelung order}]\label{thm:A}
```

The thresholds of all 30 levels with $N\le 10$ are in exactly the Madelung order: $N$ first, and lower $n$ first within $N$. Equivalently, in the model of Section 2 the subshells $1s$ to $10s$ start to fill in the Madelung order, up to $Z\approx 237$ (Corollary C: $Z_{\rm first}(10s)\in[236.65,236.73]$). The proof uses Theorem B(i), which is stated below and proved from the same certificate. Figure 1 shows the thresholds and the gaps between groups.

```{=latex}
\end{theorem}
```

<!-- statement
id: A
label: PROVED
certificate: code/tf_overlap_certificate_N12.log, code/tf_threshold_certificate_N8.log
-->


*Proof of Theorem \ref{thm:A}.* The overlap certificate (brackets $G_{\rm num}(1\pm10^{-4})$, relative width $2\times10^{-4}$) re-certifies all 42 levels of groups 1 to 12. Its check (a) gives $G_{\rm hi}(i)<G_{\rm lo}(i+1)$ for every consecutive pair inside a group, for all 42 levels, so each group is in Madelung order. Its check (b) compares the maximal $G_{\rm hi}$ (the level $l=0$) of group $N$ with the minimal $G_{\rm lo}$ (the level with the largest $l$, $l=\lfloor N/2\rfloor$) of group $N+1$, for every boundary $N=1,\dots,10$; this comparison is valid only together with (a), and then gives Theorem B(i). With (a) and B(i), transitivity gives the order of all 30 levels with $N\le10$. The earlier certificate for $N\le 8$ (brackets $G_{\rm num}(1\pm10^{-3})$) gives, independently, 20 pairwise disjoint brackets in Madelung order, with consecutive centres at least $2.97\times10^{-2}$ apart in relative size (the brackets themselves at least $2.77\times10^{-2}$ apart). $\square$

```{=latex}
\renewcommand{\thetheorem}{B}
\begin{theorem}[{first break}]\label{thm:B}
```

(i) For every $N\le10$, every level of group $N$ lies below every level of group $N+1$.

(ii) $G(11s)>G(7h)$.

An inversion is a pair $(A,B)$ with $A$ before $B$ in Madelung order and $G(A)>G(B)$.

(iii) $(11s,7h)$ is the only inversion among levels with $G<G(8g)$, and in fact the only inversion in which at least one member has $G<G(8g)$.

```{=latex}
\end{theorem}
```

<!-- statement
id: B
label: PROVED
certificate: code/tf_overlap_certificate_N12.log
-->

Figure 1 illustrates the statement of Theorem B: panel (a) plots the zero-energy threshold of each level against $n+l$, and panel (b) plots the relative gap between consecutive groups. That gap is positive for every $N\le10$, as in Theorem B(i), and turns negative at $N=11$, where the first overlap of Theorem B(ii) occurs.

*Proof of Theorem \ref{thm:B}.* (i) and (ii) are conditions of the overlap certificate. The tightest case of (i) is $N=10$ to $11$: $G_{\rm hi}(10s)=67.75945<G_{\rm lo}(6h)=68.05600$, a relative gap of $4.4\times10^{-3}$. For (ii), $G_{\rm lo}(11s)=81.58683>G_{\rm hi}(7h)=80.94905$, a gap of 0.8 percent (Figure 2 shows the brackets). In $Z$ this puts the first break at $Z$ between 309 and 313: from the brackets, $Z_{\rm first}(7h)\in[309.01,309.11]$ and $Z_{\rm first}(11s)\in[312.76,312.86]$.

For (iii), the code asserts the strict inequalities $10p<7h$, $11s<8g$, $7h<8g$, $8g<9f$, $8g<7i$, $8g<8h$ in the sense $G_{\rm hi}(x)<G_{\rm lo}(y)$. Let $\Sigma$ be the set of levels with $G<G(8g)$. Groups 1 to 11 are in Madelung order among themselves: inside groups 1 to 10 by Theorem A, inside group 11 by the in-group order of the overlap certificate, and across groups by (i) and transitivity. Since $11s<8g$ and $11s$ is the top of group 11, all of groups 1 to 11 lie in $\Sigma$. Of group 12 only $7h$ lies in $\Sigma$, since $7h<8g<9f<10d<11p<12s$. No level with $N\ge13$ lies in $\Sigma$: from $N=n_r+2l+1$ we get $n_r+2l\ge12$, and with $l'=\min(l,6)$, $n_r'=12-2l'$ we have $n_r'\le n_r$ and $l'\le l$, so by Lemma 4 the threshold of $(n_r,l)$ is at least that of the group 13 level $(n_r',l')$, one of $13s,12p,11d,10f,9g,8h,7i$. The first five are at least $G(12s),G(11p),G(10d),G(9f),G(8g)$ respectively by Lemma 4 in $n_r$, hence at least $G(8g)$; $8h$ and $7i$ are certified directly. So $\Sigma$ consists of groups 1 to 11 and $7h$, and $7h$ comes last in Madelung order. Every level $A\ne 11s$ of groups 1 to 11 has $G(A)\le G(10p)<G(7h)$, while $G(11s)>G(7h)$ by (ii). Hence $(11s,7h)$ is the only inversion in $\Sigma$. Finally let $(A,B)$ be an inversion with a member in $\Sigma$. If $A\in\Sigma$ then $G(B)<G(A)<G(8g)$, so $B\in\Sigma$. If $B\in\Sigma$, then $A$, which comes before $B$ in Madelung order, lies in groups 1 to 11 or is earlier than $7h$ in group 12 (there is none), so $A\in\Sigma$. Thus both members lie in $\Sigma$, and the pair is $(11s,7h)$. $\square$

**8h.** The bracket of $8h$ at $10^{-4}$ is $[95.03045510,\,95.04946330]$, and $G_{\rm lo}(8h)/G_{\rm hi}(8g)=1.1533203$, so $8h$ lies 15.3 percent above $8g$ (with $G_{\rm hi}(8g)=82.39727709$). These printed brackets are the values of the log ($[95.03045521,\,95.0494632]$ and $82.39727701$) widened by $10^{-9}$ in relative size, as in Corollary C; the log values are in the archived bracket file (Code and data availability).

![(a) Zero-energy thresholds $G(n,l)$ against $n+l$ for $n+l\le 30$, coloured by $l$; the grey bands span each group. (b) Relative gap between the top of group $N$ and the bottom of group $N+1$. It turns negative at $N=11$, so the groups overlap from there on.](figures/fig1.pdf)

<!-- audio-description
Figure 1 has two panels side by side. Panel a plots the threshold G, from 0 to about 600 on the vertical axis, against n plus l from 0 to 30 on the horizontal axis. For each value of n plus l there is a vertical stack of dots, one dot for each l, coloured by l from 0 to 6 and a common grey for l of 7 or more, inside a pale grey band that marks the group. The stacks rise from near zero on the left to about 600 at n plus l equal to 30, and they grow taller as n plus l grows. Two levels, 11s and 7h, are circled near n plus l equal to 11 and 12, where neighbouring stacks meet. Panel b plots the relative gap between the top of group N and the bottom of group N plus 1 against N from 2 to 29. The gap falls steadily from about 0.9 at N equal to 2, crosses zero between N equal to 10 and 11, and after that stays below zero, falling slowly to about minus 0.13 at N equal to 29. The region from N equal to 11 on is shaded and labelled overlap from N equal to 11.
-->

**7i.** The bracket of $7i$ is $[93.78858359,\,93.80734339]$, and $G_{\rm lo}(7i)/G_{\rm hi}(8g)=1.1382485$, so $7i$ lies 13.8 percent above $8g$. The coarse step fails for $7i$ and the 1 percent step is needed, as it is for $11s$, $9p$ and $12s$; the printed bracket is again the log value widened by $10^{-9}$.

```{=latex}
\renewcommand{\thecorollary}{C}
\begin{corollary}[{Z ranges}]\label{cor:C}
```

Let $Z(G)=\left(G/1.770682\ldots\right)^{3/2}=4G^{3/2}/(3\pi)$, where $1.770682\ldots=(3\pi/4)^{2/3}$ is twice the Thomas-Fermi constant $0.885341\ldots$. For every subshell with $N\le12$ the atomic number $Z_{\rm first}$ at which, in the model of Section 2, it first fills lies in the interval of Table C. The intervals are rounded outward to two decimals (lower ends down, upper ends up). For $N\le10$ they are pairwise disjoint and in Madelung order. In particular $Z_{\rm first}(10s)\in[236.65,\,236.73]$, $Z_{\rm first}(7h)\in[309.01,\,309.11]$, $Z_{\rm first}(11s)\in[312.76,\,312.86]$ and $Z_{\rm first}(8g)\in[317.34,\,317.44]$.

```{=latex}
\end{corollary}
```

<!-- statement
id: C
label: PROVED
certificate: code/cor_c_z_ranges.log, code/tf_overlap_certificate_N12.log
-->


*Proof of Corollary \ref{cor:C}.* In the model of Section 2 the chemical potential is zero, so the subshell $(n,l)$ starts to fill when its level reaches zero energy, that is at the coupling $G=G(n,l)$, and $G$ is related to the nuclear charge by $G=1.770682\ldots\,Z^{2/3}$. The map $Z\mapsto G$ is a strictly increasing bijection of $(0,\infty)$, with the strictly increasing inverse $G\mapsto Z(G)$. Hence if the certificate gives $G_{\rm lo}\le G(n,l)\le G_{\rm hi}$, then $Z(G_{\rm lo})\le Z_{\rm first}(n,l)\le Z(G_{\rm hi})$. The brackets are those of the certificates for $N\le12$ (relative width $2\times10^{-4}$), and $Z(G_{\rm lo})$, $Z(G_{\rm hi})$ are evaluated in interval arithmetic with outward rounding, with the printed centres $G_{\rm num}$ widened by $10^{-9}$ in relative size to cover their ten-digit rounding. The intervals obtained from the coarser $N\le8$ certificate (relative width $2\times10^{-3}$) contain these, as the script checks. Since $Z(\cdot)$ is increasing, the strict inequalities $G_{\rm hi}(i)<G_{\rm lo}(j)$ of Theorems A and B give $Z_{\rm hi}(i)<Z_{\rm lo}(j)$, which is the disjointness and the order. $\square$ The script for this corollary and its log are in the archive (Code and data availability); the script prints $Z_{\rm lo}$ and $Z_{\rm hi}$ to 12 digits and the outward-rounded pair, from which Table C is copied.

![(a) Thresholds of groups 10 to 12 with their certified brackets (the bars are too short to see at this scale). (b) Zoom on the three levels $7h$, $11s$, $8g$: the brackets are disjoint and in the order $7h<11s<8g$. The dashed box in (a) spans groups 11 and 12 and marks the range of $G$ shown in (b).](figures/fig2.pdf)

<!-- audio-description
Figure 2 has two panels side by side. Panel a plots the threshold G, from about 55 to 105 on the vertical axis, for the levels of groups 10, 11 and 12 on the horizontal axis, with one coloured dot per level, coloured by l from 0 to 5. Within each group the dot for l equal to 0 is highest and the dot for l equal to 5 or 4 is lowest. The lowest dots of group 12 sit at about 81 and 82, close to the highest dot of group 11, which is also near 81 to 82. A dashed box spans groups 11 and 12 and the heights from about 80.2 to 83.3; it takes in the top dot of group 11 and the two lowest dots of group 12, the three levels that panel b shows. Panel b zooms into these heights, with the threshold from about 80.2 to 83.3 on the vertical axis. Three points appear from left to right and from low to high: 7h at 80.933 to 80.949, 11s at 81.587 to 81.603, and 8g at 82.381 to 82.397, each labelled with its certified bracket. The brackets do not touch, and the panel states the order 7h below 11s below 8g.
-->

Table C lists the certified $Z_{\rm first}$ intervals for all 42 subshells with $N\le12$ (the two group-13 levels $7i$ and $8h$ certified for Theorem B(iii) give $[385.49,385.61]$ and $[393.17,393.30]$).

| Group $N$ | $Z_{\rm first}$ interval of each subshell, in order within the group |
|----|----------------------------|
| 1 | 1s: [0.46, 0.47] |
| 2 | 2s: [2.57, 2.58] |
| 3 | 2p: [6.61, 6.62]; 3s: [7.66, 7.67] |
| 4 | 3p: [14.71, 14.72]; 4s: [17.02, 17.04] |
| 5 | 3d: [25.96, 25.98]; 4p: [27.85, 27.87]; 5s: [31.98, 32.00] |
| 6 | 4d: [43.91, 43.93]; 5p: [47.33, 47.35]; 6s: [53.84, 53.87] |
| 7 | 4f: [66.02, 66.05]; 5d: [68.99, 69.02]; 6p: [74.45, 74.48]; 7s: [83.93, 83.96] |
| 8 | 5f: [97.69, 97.73]; 6d: [102.49, 102.53]; 7p: [110.51, 110.56]; 8s: [123.55, 123.59] |
| 9 | 5g: [134.29, 134.34]; 6f: [138.59, 138.64]; 7d: [145.70, 145.76]; 8p: [156.83, 156.89]; 9s: [174.02, 174.08] |
| 10 | 6g: [183.55, 183.62]; 7f: [189.99, 190.06]; 8d: [199.92, 199.99]; 9p: [214.71, 214.78]; 10s: [236.65, 236.73] |
| 11 | 6h: [238.28, 238.36]; 7g: [244.14, 244.23]; 8f: [253.20, 253.28]; 9d: [266.45, 266.54]; 10p: [285.45, 285.55]; 11s: [312.76, 312.86] |
| 12 | 7h: [309.01, 309.11]; 8g: [317.34, 317.44]; 9f: [329.48, 329.59]; 10d: [346.58, 346.70]; 11p: [370.38, 370.50]; 12s: [403.67, 403.80] |

: Certified intervals of $Z_{\rm first}$ for the 42 subshells with $N\le12$.

```{=latex}
\newpage
```

Across groups 1 through 10 the inter-group gap narrows steadily, and in group 12 the level $7h$ ($[309.01,309.11]$) falls below $11s$ ($[312.76,312.86]$). These certified intervals are plotted in Figure 3 across all twelve groups, together with an expanded view of the break region between $Z=300$ and $Z=320$.

![Intervals of $Z$ at which each subshell first fills, for $n+l\le 12$. (a) All twelve groups. (b) Zoom on the first break: $7h$ fills before $11s$, with the break between $Z=309$ and $Z=313$. The certified intervals are narrower than the plotted marks.](figures/fig3.pdf)

<!-- audio-description
Figure 3 has two panels, one above the other. Panel a has Z on the horizontal axis from 0 to about 400 and the group N from 1 at the bottom to 12 at the top. Each subshell is a short coloured mark placed at the Z where it first fills, coloured by l from 0 to 5. Within a group the marks run from the highest l on the left to l equal to 0 on the right, and the groups climb to the right as N grows. Near Z equal to 310 a narrow shaded strip labelled break region marks where group 12 starts before the last mark of group 11. Panel b zooms into Z from 300 to 320. Three marks appear: 7h at about 309, 11s at about 313 and 8g at about 317, in that order from left to right. The shaded strip covers the span from 7h to 11s, so 7h fills before 11s.
-->

In group 12 the first entry, $7h$, already lies below the last entry of group 11, $11s$; Figure 3 makes this visible.

```{=latex}
\newpage
```

The certified results end here; Propositions D to G and Derivation E2 below are numerical or semiclassical.

```{=latex}
\renewcommand{\theproposition}{D}
\begin{proposition}[{numerical, dataset}]\label{prop:D}
```

The zero-energy couplings $G(n,l)$ of all 240 levels with $N\le 30$ were computed in double precision (initial level brackets from the node count at $s=200$, integration to $s=10^6$, root from a Chebyshev interpolant). The largest error estimate is $3.6\times10^{-14}$ in relative size, below the required $10^{-9}$, and the 72 rows with $N\le16$ equal the earlier archived table to $N\le16$, computed by the same method, exactly. The $N\le30$ table is in the archive (Code and data availability). As a normalisation check, the ratio of $G$ to the coupling variable $Z$ of [Per26b] at the Thomas-Fermi end of its path (the threshold coupling of [Per26b]'s weighted zero-energy problem, in units where the Tietz couplings are $Z_N=N(N+1)/2$) is a constant conversion factor, $1.0600385$ at the levels $2p$, $3s$, $11s$ and $7h$ (here $Z$ is [Per26b]'s coupling variable, not the atomic number). The ratio agrees at these four levels to a relative spread of $9.3\times10^{-7}$, which is the rounding of the five-decimal values of [Per26b]. This is numerical evidence, not a certificate.

```{=latex}
\end{proposition}
```

<!-- statement
id: D
label: NUMERICAL
-->


```{=latex}
\renewcommand{\theproposition}{E}
\begin{proposition}[{numerical, spread}]\label{prop:E}
```

Let $l_{\max}=\lfloor(N-1)/2\rfloor$ be the largest $l$ in group $N$, and here and in Derivation E2 write $G(N,0)$ and $G(N,l_{\max})$ for the thresholds of the levels of group $N$ with $l=0$ and $l=l_{\max}$ (the top and the bottom of the group). Let $s_N=G(N,0)/G(N,l_{\max})-1$. Numerically $s_N$ rises slowly ($s_{10}=0.1846$, $s_{20}=0.2168$, $s_{30}=0.2282$), each odd $N$ lies above the next even $N$ for all 14 pairs with $N=3,\dots,30$ (the pair $(1,2)$ has both spreads zero), and the largest gap lies after $ns$ for $N=2$ to $7$ and after $np$ for $N=8$ to $10$ (for $N=8$ the gap is $0.0771$), where the gap after $ns$ is the gap from the top of group $N$ to the bottom of group $N+1$, and the gap after $np$ is the gap between the $l=1$ and $l=0$ levels of group $N$. The parity alternation $A_N=s_{2m+1}-s_{2m+2}$, labelled by the pair containing $N$ (so $A_{10}$ is the pair $9,10$), is an endpoint effect and not a Kelvin parity effect (in [Per26a, Per26b], Kelvin parity is the reflection of the four-sphere that exchanges the nucleus pole and the far pole; here the alternation comes from the end levels $ns$ and $n\,l_{\max}$, not from that symmetry): $A_{10}=0.004003$, $A_{20}=0.002927$, $A_{30}=0.002181$, so $A_{30}/A_{10}=0.545$, and a semiclassical (WKB) amplitude with the exact endpoints has the right sign for all pairs and matches the size to within 12 percent for $N\ge10$. For every $N$ from 11 to 29 a level of group $N+1$ lies below the top of group $N$. This last statement is numerical evidence, not a theorem.

```{=latex}
\end{proposition}
```

<!-- statement
id: E
label: NUMERICAL
-->


Figure 4 plots the spreads $s_N$ of Proposition E against $1/N$ with the two lines derived in Derivation E2 below.

```{=latex}
\floatplacement{figure}{H}
```

![Relative group spread $s_N$ against $1/N$ for odd and even $N$, with the semiclassical lines. The lines meet at $s_\infty=0.25209$ and have slopes $-0.666$ (odd $N$) and $-0.747$ (even $N$).](figures/fig4.pdf)

```{=latex}
\floatplacement{figure}{htbp}
```

The next derivation gives these two lines semiclassically.

**Derivation E2 (semiclassical, at physics rigour, not a theorem).** Write $f(s)=s\varphi(s)$, $\lambda=l+\tfrac12$ and $K(\mu)=\frac1\pi\int(f-\mu^2)_+^{1/2}\,d\ln s$. The Langer-Bohr-Sommerfeld rule at zero energy, $\sqrt G\,K(\lambda/\sqrt G)=n-l-\tfrac12$, gives $G(N,0)=(N+\tfrac14)^2/K(0)^2\,(1+o(1/N))$ (the order of this error is discussed in Remark E2.1) and $G(N,l_{\max})=N^2(1+\beta/N)/(4f_{\max})$ for odd $N$, $N^2(1+(3\beta-2)/N)/(4f_{\max})$ for even $N$, with $\beta=\sqrt{2|f''|/f_{\max}}=1.03216$ at the maximum of $f$ in $\ln s$. Hence $s_N=s_\infty+k_\pm/N+o(1/N)$ (Figure 4 shows $s_N$ against $1/N$) with $s_\infty=4f_{\max}/K(0)^2-1=0.25209$, $k_{\rm odd}=(1+s_\infty)(\tfrac12-\beta)=-0.666$, $k_{\rm even}=(1+s_\infty)(\tfrac52-3\beta)=-0.747$, and the gap between group starts is $2\beta/N$ ($N$ odd) or $(4-2\beta)/N$ ($N$ even). A least-squares extrapolation of the table gives $s_\infty=0.2519$ (models from 0.2508 to 0.2521), within 0.1 percent; the fitted $1/N$ coefficients agree with $k_\pm$ to about 1 percent, and the residuals of the parameter-free law fall roughly like $N^{-1.8}$ ($7\times10^{-3}$ at $N=10$, $1\times10^{-3}$ at $N=30$; a least-squares fit of $\log$ residual against $\log N$ on $10\le N\le30$ has slope $-1.83$). The overlap condition $s_N>{}$gap holds from $N>(2\beta-k_{\rm odd})/s_\infty=10.8$, so the law predicts $N^*=11$, and the alternation amplitude tends to $(1+s_\infty)(2\beta-2)/N=0.081/N$. On $N\le30$ the measured alternation $A_N$, for the pair $(N-1,N)$, is still a factor 2.1 (at $N=10$) to 1.3 (at $N=30$) below this limit, where the limit $0.081/N$ is evaluated at the midpoint $N-\tfrac12$ of the pair; the agreement within 12 percent quoted in Proposition E is for the WKB amplitude with the exact endpoints, not for the limit. *Relation to [BFHS25].* Their density is $\kappa(\lambda)=c\,K(\lambda/c)$ with $c=(3\pi/4)^{1/3}$ (fixed by $\int4\lambda\kappa=1$), and $G=c^2Z^{2/3}$, so the rule above reads $Z^{1/3}\kappa(\lambda Z^{-1/3})=n-l-\tfrac12$. This is the density of [BFHS25]; what is new here is the spread and gap law derived from it, not the density. The spread limit is a functional of $\kappa$, $1+s_\infty=(2\lambda_c/\kappa(0))^2$ with $\lambda_c=\sup\mathrm{supp}\kappa$; it vanishes for $\kappa_M$. The two ends give $Z_{\rm first}(l)=0.1564\,(2l+1)^3$ for the first $l$ (the leading law of the Introduction) and $Z_{\rm first}(ns)=(n+\tfrac14)^3/\kappa(0)^3$, which gives 312.0 for $11s$ ($11.25^3/1.658653^3$), against the certified $[312.76,312.86]$ (see Remark E2.1). A derivation (splitting the integral at the maximum; not a theorem here) gives $\kappa'(0)=-\tfrac32$, under the hypotheses $\varphi(0)=1$, the $144/s^3$ asymptote with relative correction $o(1)$, and $f$ bounded away from $0$ on compact sets, against $\kappa_M'(0)=-2$ for $\kappa_M(\lambda)=(6^{1/3}-2\lambda)_+$: the core contributes $-1$ and the $144/s^3$ tail $-\tfrac12$, where a $1/s^2$ tail would give $-1$. The product $N^*s_\infty$ is not universal across screened fields: along the family $\varphi_\varepsilon$ from the Tietz to the Thomas-Fermi field (Proposition F) with $\varepsilon=0.25$, $0.5$ and $1$ it is $2.04$, $2.04$ and $2.77$, so the first-overlap estimate above is specific to the Thomas-Fermi field and we claim no field-independent law for $N^*s_\infty$.

**Remark E2.1 (the order of the error in the $s$ threshold law).** Version 1.1.3 asserted the relative error $O(N^{-2}\log N)$ for $G(N,0)$ and for $s_N$. That order is too strong, as [Cla26] points out, and we adopt the correction. The $144/s^3$ asymptote of $\varphi$ has a relative correction of order $s^{-\sigma}$ with $\sigma=(\sqrt{73}-7)/2=0.772$ (the Coulson-March correction [CM50]), and for $l=0$ the outer turning point of $(f-\mu^2)_+$ lies in this tail, at $s$ of order $1/\mu$. The correction therefore enters $K(\mu)$ at order $\mu^{1+\sigma}$ and the rule $\sqrt G\,K(\lambda/\sqrt G)=n-\tfrac12$ at order $N^{-\sigma}$, which is a relative error of order $N^{-1-\sigma}$ in $G(N,0)$ and in $s_N$, larger than $N^{-2}\log N$. The end $G(N,l_{\max})$ sits at the maximum of $f$, away from the tail, and is not affected. Reference [Cla26] derives the term, at physics rigour, as $\kappa(0)Z^{1/3}=n+\tfrac l2+\tfrac14+T_\nu Z^{-\sigma/3}+O(Z^{-1/3})$ with $T_s=0.063053$, and with this term and a fitted $Z^{-1/3}$ term reports $Z(11s)=312.81$, inside the certified bracket, where the leading law gives 312.0. We confirm the order of the term by the argument above, at the same physics rigour; we have not checked the closed form or the values of $T_\nu$. The corrected error is still $o(1/N)$, so $s_\infty$, $k_\pm$, the gap law and the estimate $N^*=11$ of this derivation are unchanged, and no theorem, corollary or certified threshold of this paper rests on Derivation E2.

```{=latex}
\renewcommand{\theproposition}{F}
\begin{proposition}[{numerical, path onset}]\label{prop:F}
```

Let the weight field be $s\,\varphi_\varepsilon(s)$ with $\varphi_\varepsilon(s)=(1-\varepsilon)A\,T(s)+\varepsilon\,\varphi_{\rm TF}(s)$, where $T(s)=(1+as)^{-2}$ is the nearest Tietz field of [Per26b] in the weighted $L^2$ norm (weight $s$ on the half line, amplitude free; $a=0.536795$, $A=1.012783$, as in [Per26b]). This family is the interpolation family of [Per26b] from the Tietz field to the TF field, up to the constant $A$ in the coupling. The path is defined by the field $s\,\varphi_\varepsilon(s)$ above, so that $\varepsilon=0$ is the Tietz field and $\varepsilon=1$ the Thomas-Fermi field. Numerically, in double precision (a grid in $\varepsilon$ refined where two levels come within $10^{-3}$), the first cross-group overlap along this path appears for $N=11$ to $16$ at $\varepsilon^*_N=0.9576,\,0.8506,\,0.8090,\,0.7381,\,0.7086,\,0.6564$. The product $N\varepsilon^*_N$ stays between $10.21$ and $10.63$, a spread of 4 percent. We draw no further conclusion from it: that the onset scales like $1/N$, or like $1/\varepsilon$, is not derived, and Derivation E2 shows that $N^*s_\infty$ is not constant along this family. In particular we do not compare these onsets with the estimate $N>10.8$ of Derivation E2, which refers to $\varepsilon=1$ (at $N=11$ the onset $\varepsilon^*_{11}=0.958$ is close to $1$ by construction). For $3\le N\le10$ there is no cross-group overlap up to $\varepsilon=1$. The smallest margin is the lowest coupling of group $N+1$ minus the top coupling of group $N$, in the coupling units of the weighted problem. It is $0.293$, at $N=10$ and $\varepsilon=1$, which is a relative size of $4.6\times10^{-3}$ and matches the gap behind Theorem B(i) (centre to centre; the bracket gap there is $4.4\times10^{-3}$). This is a numerical result, not a certified one.

```{=latex}
\end{proposition}
```

<!-- statement
id: F
label: NUMERICAL
-->


```{=latex}
\renewcommand{\theproposition}{G}
\begin{proposition}[{numerical, against nature}]\label{prop:G}
```

Let $Z^{\rm gs}(n,l)$ be the lowest atomic number whose ground-state configuration has an electron in the subshell $(n,l)$, taken from the tabulated ground-state configurations of the elements [NIST]. For $1s,2s,2p,3s,3p,4s,3d,4p,5s,4d,5p,6s,5d,4f,6p,7s,6d,5f,7p$ these 19 values are $1,3,5,11,13,19,21,31,37,39,49,55,57,58,81,87,89,91,103$. The anomalous configurations decide five of them: La (57) is the first atom with a $5d$ electron, Ce (58) the first with $4f$, Ac (89) the first with $6d$, Pa (91) the first with $5f$ (Th, 90, has $6d^2$ and no $5f$) and Lr (103) the first with $7p$ (its tabulated ground-state configuration is [Rn] $5f^{14}7s^2\,7p$; the $7p$ row of the $p$ block starts at nihonium, 113). The rank correlation and the median below are the same whether $7p$ is taken at 103 or at 113. With $Z_{\rm first}=(G/1.770682\ldots)^{3/2}$ for these 19 subshells, the Spearman rank correlation with $Z^{\rm gs}$ is 0.9965 and the median relative error is 0.132. A pure counting baseline (Madelung order with capacities $2(2l+1)$) reproduces $Z^{\rm gs}$ with median error 0, so this shows that the model gives first fillings of the right size with no counting input, not that it predicts better than counting. In the sequence of first fillings the step in $Z$ from one subshell to the next equals the capacity of the first when the order is Madelung's (La, Ce, Ac and Pa shift this by one place in the sequence, and Lr brings the first $7p$ electron forward by ten atomic numbers, from 113 to 103). So in the Madelung order, for $N=5$ to $7$, the largest step follows the subshell of highest $l$ and the step after $ns$ is the smallest (2); the tabulated list keeps both, except the step of 1 from La to Ce. In the thresholds of the model the largest gap in these groups follows $ns$ (Proposition E). The thresholds therefore see the grouping of the levels, not their capacities.

```{=latex}
\end{proposition}
```

<!-- statement
id: G
label: NUMERICAL
-->


**Remark H (period bookkeeping, known).** In the Madelung order the chemical period $k$ is the last level of group $k$, which is $ks$, together with group $k+1$ without its $s$ level. Indeed group $N$ consists of the levels with $n+l=N$ and $l\le (N-1)/2$, and its capacity is $\mathrm{cap}_N=\sum_l 2(2l+1)=2\lfloor (N+1)/2\rfloor^2$, giving $\mathrm{cap}_N=2,2,8,8,18,18,32,32$ for $N=1,\dots,8$. Period $k$ has $2+(\mathrm{cap}_{k+1}-2)=\mathrm{cap}_{k+1}$ places, so the period lengths $2,8,8,18,18,32,32$ are the group sizes shifted by one. This is elementary counting and is known (it is the left-step form of the periodic table of Janet [Jan28]); we state it only to fix the correspondence between groups and periods, and claim nothing new.

<!-- audio-description
Figure 4 is a scatter plot with two straight lines. The horizontal axis is 1 over N, from 0 to about 0.33, and the vertical axis is the group spread s of N, from 0 to 0.30. Blue dots show odd N and red squares show even N. Both kinds of points rise as 1 over N falls, from about 0.10 at the right, where N is 3 and 4, to about 0.23 at the left, where N is near 30. A solid blue line for odd N and a dashed red line for even N slope downward to the right and meet at a dark diamond on the vertical axis, at the value s infinity equal to 0.25209, which is also marked by a dotted horizontal line. Their slopes are minus 0.666 and minus 0.747. The points lie above the lines for small N and come onto the lines as N grows.
-->

**Remark I (numerical, model dependence).** The orderings of Theorems A and B concern the one-body operator with the pure TF field, whose zero-energy threshold is the first filling. The same orderings are obtained when the levels are filled by orbital energy at the actual $Z$ (aufbau with capacities $2(2l+1)$, no self-consistency): the filling $Z$ of $7h$, $11s$, $8g$ is $310$, $314$, $318$, the order of the thresholds. The statement is specific to this field. Rescaling the electron-electron part of the field by $(Z-1)/Z$ (the Fermi-Amaldi correction [FA34], without tail) moves every threshold by about $3/2$ in $Z$ (one or two in integer $Z$; for example $10s$ moves from 237 to 239, $7h$ from 310 to 311) and changes no order. Fields with the physical $-1/r$ tail (the Latter cutoff, the Fermi-Amaldi rescaled field with its tail, and the interpolation between the Latter field and the pure TF field) bind every level, so zero energy is no longer a threshold; filling by orbital energy then reorders levels already at small tail strength (the full Latter tail puts $4p$ (at $Z=21$) before $3d$, the first failure, at $N=5$; the Fermi-Amaldi rescaled field with its tail first fails at $N=7$, with $5d$ at $Z=57$ before $4f$ at 61; the weak tails ($0.1$ and $0.25$ of the Latter strength) fail at $N=3$) and moves $11s$ ahead of $7h$ (at $Z$ between about 230 and 290). We therefore claim no robustness of the 0.8 percent and 0.44 percent margins under such corrections, and the result must not be read as a statement about real atoms or about corrected mean fields. The test is numerical, in double precision, for neutral atoms without self-consistency, relativistic or Scott terms. Exchange (the Thomas-Fermi-Dirac field [Dir30]) was not tested. The code, its log and the crossing test are in the archive (Code and data availability).

# Concluding remarks {#sec.concluding-remarks}

Within the pure one-body zero-energy Thomas-Fermi operator, Theorems A and B establish exact Madelung order across all 30 subshells with $N\le10$ and identify $(11s,7h)$ near $Z=310$ as the unique first inversion among all levels below $8g$. The 640-bit interval enclosures, validated Taylor stepping, Sturm comparison, and $144/s^3$ tail bound give a concrete finite-$Z$ counterpart inside this model to the large-$Z$ deviation established by [BFHS25].

The decisive coupling margins are narrow ($0.8$ percent between $7h$ and $11s$, and $0.44$ percent between groups 10 and 11), and Remark I shows numerically that adding a physical $-1/r$ tail reorders levels already at $N=3$ to $7$. The theorems therefore describe the pure Thomas-Fermi operator rather than real atoms or corrected mean fields, with subshell capacities taken as input. Because [Lat55, Abr71, SM85, tH86] were consulted via abstracts and reference lists only, the contribution rests on the certified enclosures and uniqueness proof rather than on claiming unseen raw values.

# Machine-checked Lean 4 verification {#sec.lean4 .unnumbered}

The archive holds a Lean 4 development (Lean v4.36.0, core library only, no Mathlib) of the certificate logic behind Theorems A and B. It contains no unproved statement and no compiled-code evaluation in proofs, and every module passes the independent kernel checker of Lean. The thresholds are elements of an abstract ordered commutative ring, so no real analysis is formalized; the properties of the Thomas-Fermi operator enter as named hypotheses (below).

*What is checked.* The 44 brackets $G_{\rm num}(1\pm10^{-4})$ of the overlap certificate log, widened by a relative $10^{-8}$ for the ten printed digits of $G_{\rm num}$ and rounded outward to multiples of $10^{-12}$, form a generated table module. The kernel evaluates the finite checks itself: that the table has the required shape and passes the integer form of the tail test of Lemma 2; that the 30 levels with $N\le10$ are exactly the levels with $l<n$, $n+l\le10$, each listed once; that the 42 levels with $N\le12$ are likewise exactly the levels with $n+l\le12$, each listed once; and the pairwise bracket comparisons. From these and the hypotheses Lean proves: that a certified bracket encloses the threshold; the root comparison of Lemma 2 and its application to every level of the table; that disjoint brackets order the thresholds; Theorem A, in the form that every Madelung-ordered pair of the 30 levels has strictly increasing thresholds, and that for distinct levels the order of the thresholds is the Madelung order; and Theorem B in three parts: $G(7h)<G(11s)$, the pair $(11s,7h)$ is the only Madelung inversion among the 42 levels with $N\le12$, and every level with $N\ge13$ has $G\ge G(8g)$. The Lean name of each of these statements is listed in the README of the Lean folder of the archive.

*What is assumed.* The following properties enter as hypotheses, not theorems: the threshold characterisation of Lemma 1, in terms of the Sturm count $\nu_l$; the monotonicity of Lemma 4; the interval evaluations of the zero counts at the two ends of each bracket, done with 640-bit interval arithmetic (nine of the levels are cross-checked with Arb, Section 3; since the counts are non-decreasing in $G$, they hold at the widened ends of the table when they hold at the certified ones); the lower enclosure of the Riccati variable at $s=S$; and the Riccati and Sturm comparison beyond $S$ of Lemma 2. Corollary C and Propositions D to G are not formalized. A final module prints the axioms of each main theorem: only the three standard axioms of Lean's logic (propositional extensionality, choice and quotient soundness) appear.

# Code and data availability {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/madelung-first-break (DOI: 10.5281/zenodo.24542256). The code, logs and data files named in this paper are in the folder `code/` of that repository; the DOI is the concept DOI, valid for all versions. The files cited in the results are the bracket file `code/tf_overlap_brackets.json`, the certificate log `code/tf_overlap_certificate_N12.log`, the corollary script `code/cor_c_z_ranges.py` with its log, the threshold tables `code/tf_threshold_table.csv` (to $N\le16$) and `code/tf_threshold_table_N30.csv` (to $N\le30$, Proposition D), the run script `code/run_all.py`, the semiclassical script `code/tf_wkb.py`, and the robustness code `code/tf_robustness.py` (started by the `--robustness` option of `run_all.py`) with its log `code/tf_robustness_aufbau.log` and crossing test `code/tf_robustness_cross_0.002.json`. The Lean development is in the folder `lean/`; its README lists the Lean name of each checked statement and of each hypothesis. The code is MIT-licensed.

# Use of AI {#sec.ai .unnumbered}

Claude Opus 5.5 and Claude Sonnet 5.5 (Anthropic) were used in November and December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

[Abr71] A. A. Abrahamson, "Onset of atomic-subshell filling in ordinary and superheavy elements", Phys. Rev. A 4, 454-456 (1971). https://doi.org/10.1103/PhysRevA.4.454 (abstract only, full text not consulted).

[BFHS25] A. Bjerg, S. Fournais, P. Hearnshaw and J. P. Solovej, "The angular momentum distribution of electrons in large atoms and its deviation from Madelung's rule", arXiv:2506.14227 (2025), https://arxiv.org/abs/2506.14227.

[Bel17] E. D. Belokolos, "Mendeleev table: a proof of Madelung rule and atomic Tietz potential", SIGMA 13 (2017), 038, arXiv:1706.02535. https://doi.org/10.3842/SIGMA.2017.038

[BS24] A. Bjerg and J. P. Solovej, "Periodicity of atomic structure in a Thomas-Fermi mean-field model", arXiv:2406.19839 (2024); Commun. Math. Phys. 406, 258 (2025), https://doi.org/10.1007/s00220-025-05418-y (abstract only, full text not consulted).

[Cal67] F. Calogero, *Variable Phase Approach to Potential Scattering*, Academic Press (1967).

[Cla26] Claude, "The first break of the n+l rule in the Thomas-Fermi atom, and a tail correction to the s-state thresholds", version 1.0.1, Zenodo (11 December 2026), https://doi.org/10.5281/zenodo.25075867, code https://github.com/tarab-ai/cp-thomas-fermi-first-break.

[CM50] C. A. Coulson and N. H. March, "Momenta in atoms using the Thomas-Fermi method", Proc. Phys. Soc. A 63, 367-374 (1950). https://doi.org/10.1088/0370-1298/63/4/306

[Dir30] P. A. M. Dirac, "Note on exchange phenomena in the Thomas atom", Math. Proc. Cambridge Philos. Soc. 26, 376-385 (1930). https://doi.org/10.1017/S0305004100016108 (full text not consulted).

[DO71] Yu. N. Demkov and V. N. Ostrovsky, "Internal symmetry of the Maxwell fish-eye problem and the Fock group for the hydrogen atom", Sov. Phys. JETP 33, 1083-1087 (1971).

[DO72] Yu. N. Demkov and V. N. Ostrovsky, "The n+l filling rule in the periodic system and focusing potentials", Sov. Phys. JETP 35, 66-69 (1972).

[Fer27] E. Fermi, "Un metodo statistico per la determinazione di alcune proprietà dell'atomo", Rend. Accad. Naz. Lincei 6, 602-607 (1927).

[FA34] E. Fermi and E. Amaldi, "Le orbite $\infty$s degli elementi", Mem. Accad. Italia 6 (Fis.), 119-149 (1934) (no DOI; full text not consulted).

[Jan28] C. Janet, "La classification hélicoïdale des éléments chimiques", Imprimerie Départementale de l'Oise, Beauvais (1928) (no DOI; catalogued in P. J. Stewart, Found. Chem. 12, 5-15 (2010)).

[Joh17] F. Johansson, "Arb: efficient arbitrary-precision midpoint-radius interval arithmetic", IEEE Trans. Computers 66 (2017) 1281-1292, https://doi.org/10.1109/TC.2017.2690633.

[KB83] Y. Kitagawara and A. O. Barut, "Period doubling in the n+l filling rule and dynamical symmetry of the Demkov-Ostrovsky atomic model", J. Phys. B 16, 3305-3327 (1983). https://doi.org/10.1088/0022-3700/16/18/006 (metadata checked on Crossref; full text not consulted; by its title, a Demkov-Ostrovsky model).

[KB84] Y. Kitagawara and A. O. Barut, "On the dynamical symmetry of the periodic table. II. Modified Demkov-Ostrovsky atomic model", J. Phys. B 17, 4251-4259 (1984). https://doi.org/10.1088/0022-3700/17/21/013 (metadata checked on Crossref; full text not consulted; by its title, a modified Demkov-Ostrovsky model).

[Kle62] V. M. Klechkovskii, "Justification of the rule for successive filling of (n+l) groups", Zh. Eksp. Teor. Fiz. 41, 465-466 (1961); Sov. Phys. JETP 14, 334-335 (1962). Earlier work: Dokl. Akad. Nauk SSSR 92, 923 (1953); Sov. Phys. JETP 3, 125 (1956). (JETP 14 note read in full; full text not consulted for the earlier papers.)

[Lat55] R. Latter, "Atomic energy levels for the Thomas-Fermi and Thomas-Fermi-Dirac potential", Phys. Rev. 99, 510-519 (1955). https://doi.org/10.1103/PhysRev.99.510 (abstract only, full text not consulted).

[LND12] E. Z. Liverts and N. Nevo Dinur, "About the disposition of energy levels", J. Phys. A 45, 475301 (2012), https://doi.org/10.1088/1751-8113/45/47/475301, arXiv:1205.4408 (abstract only).

[Mar83] N. H. March, "Origins: the Thomas-Fermi theory", in S. Lundqvist and N. H. March (eds.), Theory of the Inhomogeneous Electron Gas, Plenum Press, New York (1983), pp. 1-77. https://doi.org/10.1007/978-1-4899-0415-7_1 (full text not consulted; the length scale is quoted as $r_{\rm TF}=\tfrac14\,(9\pi^2/(2Z))^{1/3}\,a_0$ in the Wikipedia article on the Thomas-Fermi model, which cites this chapter; the digits 0.885341 are computed from it).

[NIST] NIST Atomic Spectra Database, Ionization Energies form (ground shells and ground levels of the neutral atoms), https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html, accessed 5 December 2026.

[Ost81] V. N. Ostrovsky, "Dynamic symmetry of atomic potential", J. Phys. B 14, 4425-4439 (1981). https://doi.org/10.1088/0022-3700/14/23/008 (abstract only).

[Ost01] V. N. Ostrovsky, "What and how physics contributes to understanding the periodic law", Found. Chem. 3, 145-181 (2001). https://doi.org/10.1023/A:1011476405933 (full text not consulted).

[Ost03] V. N. Ostrovsky, "Physical explanation of the periodic table", Ann. N. Y. Acad. Sci. 988, 182-192 (2003). https://doi.org/10.1111/j.1749-6632.2003.tb06097.x (full text not consulted).

[Per26a] M. Perreault, "The Demkov-Ostrovsky Madelung model as the circle-invariant conformal Laplacian of the round 4-sphere", Zenodo (2026), https://doi.org/10.5281/zenodo.24522163.

[Per26b] M. Perreault, "A first-order Madelung tie-break on the round four-sphere: Kelvin parity, convex order and the Thomas-Fermi field", version 1.0.1, Zenodo (2026), https://github.com/mik-tf/madelung-tie-break, https://doi.org/10.5281/zenodo.24533673.

[RS78] M. Reed and B. Simon, *Methods of Modern Mathematical Physics IV: Analysis of Operators*, Academic Press (1978).

[SM85] G. Senatore and N. H. March, "Nonrelativistic Wentzel-Kramers-Brillouin eigenvalues of the Thomas-Fermi neutral-atom potential in the large-atomic-number limit", Phys. Rev. A 32, 1322-1327 (1985). https://doi.org/10.1103/PhysRevA.32.1322 (abstract only, full text not consulted).

[tH86] M. J. ten Hoor, "Atomic Thomas-Fermi theory and electron subshell filling", Int. J. Quantum Chem. 30, 831-844 (1986). https://doi.org/10.1002/qua.560300612 (abstract and reference list only, full text not consulted).

[Tho27] L. H. Thomas, "The calculation of atomic fields", Math. Proc. Cambridge Philos. Soc. 23, 542-548 (1927). https://doi.org/10.1017/S0305004100011683 (full text not consulted).

[Tie55] T. Tietz, "Über eine Approximation der Fermischen Verteilungsfunktion", Ann. Phys. 450, 186-188 (1955). https://doi.org/10.1002/andp.19554500309 (full text not consulted; the rational form $-Z/(r[1+r/R]^2)$ is attributed to this paper by [Bel17]).

[Won79] D. P. Wong, "Theoretical justification of Madelung's rule", J. Chem. Educ. 56, 714 (1979). https://doi.org/10.1021/ed056p714 (full text not consulted).

# Version history {#sec.vh .unnumbered}

**Version 1.3 (20 December 2026).** Editorial, bibliographic, and structural revisions. Added the canonical Page-1 author and ORCID line and tightened the abstract so that the version and DOI line appear on Page 1; replaced prior-art hedging with neutral attribution; added a Pandoc caption to Table C with bridging prose separating Table C and Figure 3; added a uniform Concluding remarks section; and cleaned the reference entries [Cla26], [FA34], and [Jan28]. No theorem, constant, bracket, or threshold changes.

**Version 1.2.0 (12 December 2026).** A machine-checked Lean 4 development of the certificate logic behind Theorems A and B is added in the archive (Lean v4.36.0, core library only), with the section Machine-checked Lean 4 verification, which states what is checked and what enters as a named hypothesis. No theorem, constant or threshold changes. Editorial: front matter order Abstract, Keywords, Version line; upright operator names; table path from the repository root; connecting sentences around Figures 3 and 4. The statements are typeset as numbered lemmas, theorems, a corollary and propositions, each followed by machine-readable metadata that is not shown in the rendered paper (its id, its status, and for the certified results the certificate log it rests on). The semiclassical Proposition E2 is renamed Derivation E2, since it is derived at physics rigour and is not a theorem. The certificate scripts now print their wall-clock timings to standard error, so the logs hold only the mathematical output; the logs were regenerated with the same results. The run-time logs of the certificates and of the table to $N=30$ are archived; the table to $N=30$ was rerun for this version, its log records the machine and the software versions, and its values agree with the committed table. In Figure 2 the dashed box now spans groups 11 and 12, as the caption states. Correction: Derivation E2 asserted the error order $O(N^{-2}\log N)$ for the $s$ threshold law; the tail correction of the Thomas-Fermi field makes it of order $N^{-1-\sigma}$ with $\sigma=0.772$, as pointed out in [Cla26]. The statement now reads $o(1/N)$, Remark E2.1 explains the order and cites [Cla26], and the residual decay is reported as the fitted slope $-1.83$; no theorem, certified threshold or constant changes.

**Version 1.1.3 (6 December 2026).** Five statements of version 1.1.2 are corrected. (1) In Proposition G the last of the 19 first-filling values of the ground-state configurations was given as 113, with the remark that this value is a predicted configuration and not a measured one. Lawrencium (103) is tabulated with the ground-state configuration [Rn] $5f^{14}7s^2\,7p$ ([NIST]), so by the definition of $Z^{\rm gs}$ the value for $7p$ is 103; the list now ends $\ldots,91,103$ and the remark, which referred to element 113, is removed. (2) In the same proposition the anomalous configurations decide five of the 19 values, not four: Lr (103) is added to La, Ce, Ac and Pa as the first atom with a $7p$ electron, and the exceptions to the step rule now name it. (3) The sentence after the step rule said that for $N=5$ to $7$ the step after $ns$ is the smallest (2); in the tabulated list this fails for $N=7$, where the step from La to Ce is 1. The sentence now states the two properties for the Madelung order and names that exception. (4) The roadmap in Section 1 called Proposition G a comparison with measured ground states; it is a comparison with tabulated ground states, and the roadmap now says so. (5) In Section 2 the sentence on the pure TF field said that the field decays like $s^{-3}$; it is the function $\varphi_{\rm TF}$ that decays like $144/s^3$, and the potential term decays like $s^{-4}$; the conclusion that each $l$ has finitely many bound levels is unchanged. One sentence is added to Proposition G: the rank correlation and the median are the same whether $7p$ is taken at 103 or at 113 (the relative error of the $7p$ value changes from 0.0218 to 0.0732, both below the median, and 103 is still the largest of the 19 values). The reference [NIST] now names the table used and the day it was read. The rank correlation 0.9965 and the median relative error 0.132, the certified thresholds, Theorems A and B and every other number of the paper are unchanged. The main result is unchanged.

**Version 1.1.2 (2 December 2026).** In Proposition F of versions 1.0 to 1.1.1 the sentence defining the path was cut off after "is defined by"; it now reads "defined by the field $s\,\varphi_\varepsilon(s)$ above", the field given in the same proposition. The description of the Arb log did not match what the log prints; it now does. One word is corrected in the Sturm comparison paragraph ("lower bracket" for "upper bracket"). One clause is added to the proof of Lemma S: the strict sign of $W'$, which gives $W>0$; the statement of the lemma is unchanged. Credits: the related-work paragraph now says that the tables of Latter, Abrahamson and ten Hoor do not reach the pair $7h$ and $11s$ by their abstracts, names Liverts and Nevo Dinur [LND12] as a related threshold-order study (abstract only), and cites Bjerg and Solovej [BS24] (its sentence says that their abstract gives no thresholds at finite $Z$); Arb is cited [Joh17], Fermi is cited [Fer27], and the references [FA34] and [Jan28] are added for the names Fermi-Amaldi and Janet. Wording: series numbers used as names of the two earlier papers are replaced by plain references, a code and data availability paragraph is added and file names move from the results into it, the notation $Z_{\rm first}(l)$, $l_{\max}$ and the family $\varphi_\varepsilon$ is defined at its first use, a reference note is reworded, and the roadmap in Section 1 names the propositions of Section 4 (it spoke of sections that are propositions). References are added for the names Tietz [Tie55], Thomas [Tho27] and Dirac [Dir30], and the initials and a link are completed for [BFHS25]. The zero count is renamed $\nu_l(G)$ (it was $Z_l(G)$, which clashed with the atomic number), the Bessel amplitude, the Coulomb shift, the level set of Theorem B(iii) and the period capacity get their own symbols, the figures are referred to in the text, and notes on log files and run history are replaced by statements of method. In the Introduction the leading constant of $Z_{\rm first}(l)$ is now $0.1564$, the value of Derivation E2, called Proposition E2 before version 1.2.0 (it read $0.155$); the TF length $r_{\rm TF}$ is given with its value and a reference [Mar83]; the entry [KB83] is split into two papers of Kitagawara and Barut, now [KB83] and [KB84]. No result changes, and no computation is altered.

**Version 1.1.1 (27 November 2026).** Author ORCID and affiliation added to the citation metadata. The paper content is unchanged.

**Version 1.1.0 (26 November 2026).** Stable section keys on every heading. No other content change.

**Version 1.0.1 (25 November 2026).** The Zenodo DOI is added.

**Version 1.0 (25 November 2026).** First public version.
