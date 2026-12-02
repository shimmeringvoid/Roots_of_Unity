# Leaf addresses for Newton's method on $z^n - 1$

### Newton's map as a left shift

**Rafael Espericueta** &nbsp;·&nbsp; December 2026 &nbsp;·&nbsp; *written with Claude (Anthropic); see [Section 10](#10-about-this-note)*

> **Abstract.** Apply Newton's method to $z^n - 1$ and colour each starting point by the root it converges to. The connected coloured regions of the resulting fractal, its *leaves*, can be given addresses, finite words in the symbols $0, \dots, n-1$, so that one Newton step deletes the first symbol of the address. The address of a leaf is the list of the sectors between consecutive roots that the leaf passes through under iteration, followed by the root it ends on. We prove that this address is faithful and say exactly which words occur. Then we explain what an address means in the picture: the points where leaves meet form an $n$-ary tree, every leaf away from the roots is a lens along an edge of that tree, and inside each leaf the itinerary continues as the binary expansion of an angle. The arguments are elementary, and every statement is also tested numerically with the code in this repository.

![Figure 1](figures/fig1_addresses_n3.png)

**Figure 1.** Newton's method for $z^3 - 1$. Left: every leaf large enough to hold a label carries its address, and the arrows follow one orbit of leaves. Right: a zoom on one junction. (Click any figure for full resolution.)

## Contents

1. [Introduction](#1-introduction)
2. [The map and its leaves](#2-the-map-and-its-leaves)
3. [Wedges](#3-wedges)
4. [Addresses](#4-addresses)
5. [Junctions, lenses and the tree](#5-junctions-lenses-and-the-tree)
6. [Inside a leaf: the itinerary in binary](#6-inside-a-leaf-the-itinerary-in-binary)
7. [Other values of n, and remarks](#7-other-values-of-n-and-remarks)
8. [Numerical checks](#8-numerical-checks)
9. [Code](#9-code)
10. [About this note](#10-about-this-note)

## 1. Introduction

Newton's method for a polynomial $f$ replaces a guess $z$ by $N(z) = z - f(z)/f'(z)$. For $f(z) = z^n - 1$ the roots are the $n$-th roots of unity and

```math
N(z) \;=\; z - \frac{z^n - 1}{n z^{n-1}} \;=\; \frac{(n-1)\,z^n + 1}{n\,z^{n-1}} .
```

Colouring each point of the plane by the root its orbit converges to gives one of the best known fractals. Looking at it for a while one notices that it is made of leaf-shaped regions, and that each leaf is mapped by $N$ onto another leaf, "closer" to a root, until after finitely many steps it lands on the big leaf that contains the root itself.

This note describes a way of labelling the leaves for which that motion becomes as simple as it could be:

> **Every leaf has an address $s_0 s_1 \dots s_{d-1}\cdot k$, a finite word in the symbols $0,\dots,n-1$, and $N$ maps the leaf with address $s_0 s_1 \dots s_{d-1}\cdot k$ onto the leaf with address $s_1 \dots s_{d-1}\cdot k$.**

Here $k$ is the root the leaf converges to, and the $s_j$ record which of the $n$ sectors between consecutive roots the leaf and its successive images lie in. In the language of dynamics, $N$ acts on the set of leaves as a left shift.

What is shown, in order:

* **Wedges (Section 3).** Cut the plane along the rays from the origin through the roots. This leaves $n$ sectors, the *wedges*. $N$ maps each wedge one-to-one onto the plane slit along two rays (Lemma 2).
* **Addresses (Section 4).** Different leaves have different addresses, and a word is an address exactly when its root $k$ is not one of the two roots that bound the last wedge $s_{d-1}$. So $(n-2)n^d$ leaves need exactly $d$ steps to reach the leaf of a root (Theorem 4).
* **Junctions and lenses (Section 5).** The points where leaves meet are the origin and its iterated preimages. They form an $n$-ary tree. Every leaf other than the $n$ leaves of the roots is a lens that joins a junction to one of its children, and each parent-child pair is joined by $n-2$ lenses. So an address is a path from the origin through that tree, followed by a colour (Proposition 6, Corollary 7).
* **Binary angles (Section 6).** Once an orbit has reached the leaf of root $k$, its itinerary uses only the two symbols $k$ and $k-1$, and it spells the binary digits of an angle. On the rim of a single leaf the shift is the angle-doubling map (Propositions 8 and 9).

**How much of this is new.** Probably none of it in substance. The rays from the roots to $\infty$ form the simplest example of the *channel diagram* of a Newton map, and their iterated preimages of its *Newton graph*. These objects go back to the study of the accesses to $\infty$ by Hubbard, Schleicher and Sutherland [[HSS]](#references), and they are the basis of the classification of Newton maps whose critical orbits are finite by Drach, Mikulich, Rückert and Schleicher [[DMRS]](#references) and by Lodge, Mikulich and Schleicher [[LMS1]](#references), [[LMS2]](#references). For $z^n - 1$ all of that machinery can be made completely explicit with elementary arguments, and that is what is done here. We did not find this explicit coding written down for $z^n-1$, but we make no claim of novelty.

**How much of this is proved.** Sections 3 to 6 contain complete proofs, modulo three standard facts from complex dynamics that are quoted in Section 2. Independently of the proofs, every statement was tested numerically (Section 8).

**Conventions.** Throughout, $n \ge 3$. Indices of roots and wedges are integers modulo $n$. Words are written without separators, and a dot is put before the final root, as in $012\cdot 1$; the dot has no meaning beyond readability. $\widehat{\mathbb{C}} = \mathbb{C}\cup\lbrace\infty\rbrace$ is the Riemann sphere.

## 2. The map and its leaves

**Roots.** Let $\rho_k = e^{2\pi i k/n}$ for $k \in \mathbb{Z}/n$. We call $k$ the *colour* of the root $\rho_k$.

**Formulas.**

```math
N(z) = \frac{(n-1)z^n + 1}{n z^{n-1}}, \qquad N'(z) = \frac{(n-1)(z^n-1)}{n z^n}.
```

$N$ is a rational map of degree $n$. It commutes with the rotation $z \mapsto \rho_1 z$ and with complex conjugation, hence with the reflection in any line through the origin and a root, and in any line bisecting the angle between two consecutive roots.

**Fixed points and critical points.** The fixed points of $N$ in $\widehat{\mathbb{C}}$ are the roots, where $N' = 0$, and $\infty$, which is repelling: $N(z) = \tfrac{n-1}{n}z + O(z^{1-n})$ near $\infty$. The critical points are the roots and the origin, which is a pole of order $n-1$. Since $N(0) = \infty$, every critical point is either fixed or lands on a fixed point in one step.

**Three standard facts.** We use the following, for which we refer to Milnor's book [[M]](#references).

* **(F1) The Fatou set.** The Fatou set of $N$ is the set of points whose orbit converges to a root. (Every component of the Fatou set of a rational map is eventually periodic, and a periodic component belongs to an attracting or parabolic basin, a Siegel disc or a Herman ring. A superattracting cycle contains a critical point, and each of the other kinds needs a critical point with an infinite forward orbit. Here the only critical orbits are the roots and $0\mapsto\infty$.) The complement, the Julia set, contains $0$ and $\infty$.
* **(F2) Images of components.** A rational map sends each component of its Fatou set onto a component of its Fatou set, and this restriction is a proper map. So it has a degree, and if the degree is one it is a conformal isomorphism.
* **(F3) Böttcher's theorem.** If a root $\rho$ is the only critical point in the component $A$ of the Fatou set that contains it, there is a conformal isomorphism $\varphi : A \to \mathbb{D}$ onto the unit disc with $\varphi(\rho) = 0$ and $\varphi(N(z)) = \varphi(z)^2$ ([[M]](#references), Theorem 9.3). It is unique.

**Leaves.** A *leaf* is a connected component of the Fatou set. By (F1) all points of a leaf converge to the same root, whose index is the *colour* of the leaf. The leaf that contains $\rho_k$ is the *root leaf* $A_k$. By (F2), $N$ maps leaves onto leaves, and $N(A_k) = A_k$. The *depth* of a leaf $U$ is the least $d \ge 0$ for which $N^d(U)$ is a root leaf.

The only critical point in $A_k$ is $\rho_k$, because the other roots lie in other leaves and the origin is not in the Fatou set. So (F3) applies and gives $\varphi_k : A_k \to \mathbb{D}$. In particular every point of $A_k$ has exactly two preimages in $A_k$, counted with multiplicity.

**The rays through the roots.** Let

```math
R_k = \rho_k\cdot(0,\infty) \qquad\text{and}\qquad L_k = \rho_k\cdot[1,\infty) \subset R_k
```

be the open ray from the origin through $\rho_k$ and its part from the root outwards.

**Lemma 1 (the rays).** $N$ maps each of the two halves $\rho_k\cdot(0,1]$ and $\rho_k\cdot[1,\infty)$ of $R_k$ one-to-one onto $L_k$, and $R_k \subset A_k$. Moreover $\varphi_k$ maps $R_k$ onto the diameter $(-1,1)$ and $L_k$ onto $[0,1)$.

*Proof.* By symmetry take $k = 0$. For real $r \gt 0$,

```math
N(r) = \frac{1}{n}\Big( \underbrace{r + \dots + r}_{n-1} + r^{1-n} \Big) \;\ge\; \big(r^{n-1}\cdot r^{1-n}\big)^{1/n} = 1
```

by the inequality between arithmetic and geometric means, with equality only for $r = 1$. The derivative $N'(r) = (n-1)(r^n-1)/(nr^n)$ is negative on $(0,1)$ and positive on $(1,\infty)$, and $N(r)\to\infty$ as $r\to0$ or $r\to\infty$; this gives the first statement. Also $N(r) \lt r$ when $r \gt 1$. So for every $r \gt 0$ the sequence $N(r), N^2(r), \dots$ decreases and stays $\ge 1$; it converges to a fixed point in $[1,\infty)$, which must be $1$. The ray is connected, lies in the Fatou set by (F1) and contains the root, so $R_0 \subset A_0$.

Let $\sigma$ be complex conjugation. It preserves $A_0$ and commutes with $N$, so $z \mapsto \overline{\varphi_0(\sigma z)}$ is again a Böttcher map, and by uniqueness it equals $\varphi_0$. Hence $\varphi_0$ maps the points of $A_0$ fixed by $\sigma$ onto the points of $\mathbb{D}$ fixed by conjugation. The former are $A_0 \cap \mathbb{R} = R_0$ (the negative real axis does not meet $A_0$; this is Lemma 3(a), whose proof uses only the first part of the present lemma), the latter are $(-1,1)$. Finally $N(L_0) = L_0$, and of the two radii $[0,1)$ and $(-1,0]$ only the first is mapped into itself by squaring. $\blacksquare$

## 3. Wedges

The $n$ rays $R_k$ cut the punctured plane into $n$ open sectors. **Wedge $s$** is the one between root $s$ and root $s+1$:

```math
W_s = \lbrace\, z \neq 0 \;:\; 2\pi s/n \lt \arg z \lt 2\pi(s+1)/n \,\rbrace, \qquad s \in \mathbb{Z}/n .
```

Let

```math
\Omega_s = \mathbb{C} \setminus (L_s \cup L_{s+1}) \qquad\text{and}\qquad \Omega = \mathbb{C} \setminus (L_0 \cup \dots \cup L_{n-1}) = \Omega_0\cap\dots\cap\Omega_{n-1}
```

be the plane slit along the rays from the two roots at the corners of wedge $s$ to $\infty$, and the plane slit along all $n$ such rays.

**Lemma 2 (each wedge is a copy of the slit plane).** For every $s$, $N$ maps the wedge $W_s$ one-to-one, hence conformally, onto $\Omega_s$. In particular every point of $\Omega$ has exactly $n$ preimages under $N$, one in each wedge.

*Proof.* The solutions of $N(z) = w$ are the roots of the polynomial $P_w(z) = (n-1)z^n - n w z^{n-1} + 1$, which has degree $n$ and satisfies $P_w(0) = 1$. Fix $s$. The boundary of $W_s$ consists of the origin and the rays $R_s$ and $R_{s+1}$, and by Lemma 1 a root of $P_w$ on $R_s$ or $R_{s+1}$ forces $w \in L_s\cup L_{s+1}$. So for $w\in\Omega_s$ no root of $P_w$ lies on the boundary of $W_s$. Since the roots depend continuously on $w$ and stay bounded when $w$ does, the number of roots in $W_s$, counted with multiplicity, is the same for all $w$ in the connected set $\Omega_s$. For $w = 0$ the equation is $z^n = -1/(n-1)$, whose solutions $(n-1)^{-1/n}e^{i\pi(2t+1)/n}$ lie one in each wedge. So every point of $\Omega_s$ has exactly one preimage in $W_s$, and it is a simple root.

It remains to see that no point of $W_s$ is mapped into $L_s\cup L_{s+1}$. Let $w\in L_s$. By Lemma 1, two of its $n$ preimages (counted with multiplicity) lie on $R_s$. By what was just proved, applied to the other wedges, each of the $n-2$ wedges $W_t$ with $t\notin\lbrace s-1, s\rbrace$ contains one, because $L_s\subset\Omega_t$ for these $t$. That makes $n$, so there is none in $W_s$ or $W_{s-1}$. The same argument applies to $L_{s+1}$. $\blacksquare$

So each wedge carries an inverse branch of $N$: we write

```math
g_s : \Omega_s \to W_s, \qquad N\circ g_s = \mathrm{id}_{\Omega_s}, \qquad g_s\circ N = \mathrm{id}_{W_s},
```

for the inverse of $N$ on wedge $s$. Since $W_s \subset \Omega \subset\Omega_t$ for all $s$ and $t$, these branches can be composed freely. Figure 2 shows the lemma for $n = 3$.

![Figure 2](figures/fig2_wedge_is_a_copy.png)

**Figure 2.** Lemma 2 for $n=3$. Wedge 0 (left) is mapped one-to-one onto the plane slit along the rays from roots 0 and 1 (right). The curve inside the wedge that is mapped to the third slit is drawn solid as well; together with the preimages of the segments from the origin to the roots (dashed) it divides the wedge into the pieces that go to the three wedges.

**Lemma 3 (where the leaves sit).**

**(a)** $A_k \subset W_{k-1} \cup R_k \cup W_k$. Every leaf other than a root leaf lies in a single wedge, and in $\Omega$.

**(b)** If $w \in A_k \setminus L_k$, then $g_k(w)$ and $g_{k-1}(w)$ belong to $A_k$.

**(c)** For every pair $(s,k)$ with $k \notin \lbrace s, s+1\rbrace$ the set $V_{s,k} = g_s(A_k)$ is a leaf of depth 1 and colour $k$, contained in $W_s$, and $N : V_{s,k} \to A_k$ is a conformal isomorphism. These $n(n-2)$ leaves are all the leaves of depth 1.

*Proof.* (a) Leaves are connected, pairwise disjoint, and do not contain the origin. $A_k$ contains $R_k$ and is disjoint from the other rays, which lie in other root leaves. So it lies in the component of $\mathbb{C}\setminus(\lbrace 0\rbrace \cup \bigcup_{j\ne k} R_j)$ that contains $R_k$, which is $W_{k-1}\cup R_k\cup W_k$. A leaf that is not a root leaf misses all the rays, so it lies in one wedge and in $\Omega$.

(b) The point $w$ has two preimages in $A_k$, counted with multiplicity (Section 2). By (a) they lie in $W_{k-1}\cup R_k \cup W_k$, by Lemma 1 not on $R_k$, and by Lemma 2 there is exactly one preimage in each of $W_{k-1}$ and $W_k$, and it is simple. So the two preimages are $g_{k-1}(w)$ and $g_k(w)$.

(c) Let $k\notin\lbrace s,s+1\rbrace$. Then $A_k$ is disjoint from $L_s\subset A_s$ and $L_{s+1}\subset A_{s+1}$, so $A_k\subset\Omega_s$ and $g_s(A_k)$ is defined. It is a connected subset of the Fatou set, so it lies in a single leaf $V$; and $V$ is not a root leaf, because it has colour $k$ and meets $W_s$, while $A_k\cap W_s=\varnothing$ by (a). So $V\subset W_s$, $N(V)$ is the leaf $A_k$, and every $z\in V$ satisfies $z = g_s(N(z))\in g_s(A_k)$. Thus $V = g_s(A_k)$, it has depth 1, and $N$ is the inverse of $g_s$ on it.

Conversely let $V$ be a leaf of depth 1 with $N(V) = A_k$, and let $W_s$ be its wedge. If $k\in\lbrace s,s+1\rbrace$, pick $z\in V$ with $N(z)\notin L_k$; then $z = g_s(N(z))\in A_k$ by (b), which is absurd. So $k\notin\lbrace s,s+1\rbrace$ and $V\subset g_s(A_k) = V_{s,k}$, hence $V = V_{s,k}$. $\blacksquare$

For $n = 3$ there is one leaf of depth 1 in each wedge, of the colour of the opposite root. In general the $n-2$ leaves of depth 1 in wedge $s$ have all the colours except $s$ and $s+1$ (Figures 1 and 5).

## 4. Addresses

**Definition.** Let $U$ be a leaf of depth $d$ and colour $k$. For $0\le j \lt d$ the leaf $N^j(U)$ is not a root leaf, so by Lemma 3(a) it lies in a single wedge $W_{s_j}$. The **address** of $U$ is the word

```math
a(U) \;=\; s_0\, s_1 \cdots s_{d-1}\cdot k .
```

The address of the root leaf $A_k$ is the one-letter word $k$. Write $\sigma$ for the map on words that deletes the first letter (and leaves one-letter words alone).

**Theorem 4 (addresses).**

**(i)** $a(N(U)) = \sigma(a(U))$ for every leaf $U$.

**(ii)** Different leaves have different addresses.

**(iii)** A word $s_0\cdots s_{d-1}\cdot k$ with $d\ge 1$ is the address of a leaf if and only if $k \notin \lbrace s_{d-1}, s_{d-1}+1\rbrace$, that is, if and only if $k$ is not one of the two roots that bound the last wedge.

**(iv)** There are exactly $(n-2)n^{d}$ leaves of depth $d \ge 1$, namely $(n-2)n^{d-1}$ of each colour.

**(v)** If $U$ has depth $d$ and colour $k$, then $N^d : U \to A_k$ is a conformal isomorphism. In particular $U$ contains exactly one point that lands on the root after exactly $d$ steps, its **centre**.

*Proof.* (i) is immediate from the definition, because $N(U)$ has depth $d-1$ and the same colour.

**Main step.** Let $V$ be a leaf that is not a root leaf. Then for each $s$ there is exactly one leaf in $W_s$ that $N$ maps onto $V$, namely $g_s(V)$, and $N: g_s(V)\to V$ is a conformal isomorphism.

Indeed $V \subset \Omega$ by Lemma 3(a), so $g_s(V)$ is defined. If $U$ is a leaf with $N(U) = V$, then $U$ is not a root leaf, so it lies in some wedge $W_s$, and each of its points satisfies $z = g_s(N(z))$; hence $U \subset g_s(V)$. Conversely $g_s(V)$ is connected and lies in the Fatou set, so it is contained in a single leaf $U'$; then $N(U')$ is a leaf that meets $V$, so $N(U') = V$, and by what was just said $U' \subset g_s(V)$. Thus $U' = g_s(V)$, it is the only leaf in $W_s$ that is mapped onto $V$, and on it $N$ is the inverse of $g_s$.

Consequently, for every $d\ge1$, the map that sends a leaf $U$ to the pair formed by its wedge and its image $N(U)$ is a bijection from the leaves of depth $d+1$ onto the pairs (wedge, leaf of depth $d$). By Lemma 3(c) the leaves of depth 1 correspond bijectively to the pairs $(s,k)$ with $k\notin\lbrace s, s+1\rbrace$, and $N$ maps each of them isomorphically onto a root leaf. Statements (ii) to (v) follow by induction on the depth. $\blacksquare$

**Reading an address off a single orbit.** In practice one does not follow a leaf but a point. Let $z$ be a point of the Fatou set and let $s_j$ be the wedge that contains $N^j(z)$. If the orbit converges to $\rho_k$, then by Lemma 3 the symbols $s_j$ belong to $\lbrace k-1,k\rbrace$ from the moment the orbit enters $A_k$ (a point on the ray $R_k$ itself may be given either symbol), and the last symbol before that moment does not. So we have the following rule.

> The address of the leaf of $z$ is the itinerary $s_0 s_1 s_2\dots$ cut after its last symbol outside $\lbrace k-1, k\rbrace$, followed by $k$.

This is the function `address` in [`newton_leaves.py`](newton_leaves.py). For example, for $n = 3$ the point $z = -0.584 - 0.131i$ has itinerary $1, 2, 0, 1, 1, 2, 2, 2, \dots$ and converges to root 2, so it lies in the leaf $120\cdot 2$.

**Each wedge is a copy of the whole picture.** By Lemma 2, wedge $s$ is a conformal copy of the plane slit along two rays. The main step of the proof says what this copy does to the leaves: wedge $s$ contains exactly one copy $g_s(V)$ of every leaf $V$ that is not a root leaf, and its address is the address of $V$ with $s$ written in front. The $n-2$ root leaves that do not border the wedge are copied onto the leaves $V_{s,k}$, and the two that do are slit, and are copied onto the parts of themselves that lie inside the wedge. Prepending a symbol to an address means passing to the copy inside the corresponding wedge. Deleting it is what $N$ does.

**Examples.** For $n = 3$ the leaves of depth 1 are $0\cdot 2$, $1\cdot 0$ and $2\cdot 1$: the three "beads" attached to the origin in Figure 1. The nine leaves of depth 2 are obtained by writing 0, 1 or 2 in front of these. The arrows in Figure 1 show the orbit

```math
2221\cdot 0 \;\to\; 221\cdot 0 \;\to\; 21\cdot 0 \;\to\; 1\cdot 0 \;\to\; 0 .
```

## 5. Junctions, lenses and the tree

The address of a leaf was defined by iterating. This section describes how to read it off the picture.

**Junctions.** A *junction* is a point of $\bigcup_{m\ge0} N^{-m}(0)$: the origin or one of its iterated preimages. Junctions lie in the Julia set, hence in $\Omega$. For a word $u = u_0u_1\cdots u_{m-1}$ put

```math
p(u) = G_u(0), \qquad\text{where}\quad G_u = g_{u_0}\circ g_{u_1}\circ\dots\circ g_{u_{m-1}} : \Omega\to W_{u_0},
```

and $p(\varnothing) = 0$ for the empty word. By Lemma 2, $u\mapsto p(u)$ is a bijection from the words of length $m$ onto $N^{-m}(0)$: *a junction is named by its itinerary*. Clearly $N(p(u)) = p(\sigma u)$. We call $p(us)$, for $s\in\mathbb{Z}/n$, the *children* of $p(u)$. This makes the set of junctions an $n$-ary tree with the origin as its root. Note the two different operations: $N$ deletes the *first* letter of the name of a junction, passing to the parent deletes the *last*.

We say that a leaf $U$ *touches* a point $p$ if $p$ lies on the boundary of $U$.

**Lemma 5 (the leaves at $\infty$ and at the origin).**

**(a)** The only leaves that touch $\infty$ are the root leaves.

**(b)** Exactly $n(n-1)$ leaves touch the origin: the $n$ root leaves and the $n(n-2)$ leaves $V_{s,k}$ of depth 1. Each of them contains exactly one of the $n(n-1)$ arcs of $N^{-1}(L_0\cup\dots\cup L_{n-1})$ that end at the origin. These arcs leave the origin in the directions $2\pi j/(n(n-1))$, $j\in\mathbb{Z}/n(n-1)$, and the arc with $j = s(n-1)+t$, $0\le t\le n-2$, lies in $A_s$ if $t = 0$ (it is the ray $R_s$) and in $V_{s,s-t}$ if $t\ge 1$.

*Proof.* (a) First an observation. Near $\infty$ the map $N$ is a homeomorphism onto a neighbourhood of $\infty$, and for $\vert z\vert\ge1$ we have $\vert N(z) - \tfrac{n-1}{n}z\vert \le \tfrac1n$. So there is $M_0$ such that every $w$ with $\vert w\vert \gt M_0$ has exactly one preimage with $\vert z\vert\ge 1$, its *large preimage*, and it is close to $\tfrac{n}{n-1}w$. For $w$ in the connected set $W_t\cap\lbrace \vert w\vert \gt M_0\rbrace\subset\Omega$ the large preimage depends continuously on $w$ and never lies on a ray, so it stays in one wedge. When $w$ is on the bisector of $W_t$, the reflection in that bisector permutes the preimages of $w$ and must fix the large one, which therefore lies on the line of the bisector, and on the bisector itself because it is close to $\tfrac{n}{n-1}w$. In short: if $\vert z\vert\ge 1$, $N(z)\in\Omega$ and $\vert N(z)\vert \gt M_0$, then $z$ and $N(z)$ lie in the same wedge.

Now suppose a leaf $U$ that is not a root leaf touches $\infty$, and let $W_s$ be its wedge. Since $N$ is continuous on the sphere and fixes $\infty$, the leaf $N(U)$ touches $\infty$ as well. Choose $z\in U$ with $\vert z\vert\ge1$ and $\vert N(z)\vert \gt M_0$; because $U$ is open we can also arrange that $N(z)$ is not on any $L_j$. By the observation, $N(z)\in W_s$. If $N(U)$ were a root leaf $A_k$, then $U = V_{s,k}$ with $k\notin\lbrace s,s+1\rbrace$, and $N(z)$ would be a point of $A_k\cap W_s$, which is empty by Lemma 3(a). So $N(U)$ is again a leaf that is not a root leaf and touches $\infty$. Repeating the argument, no iterate of $U$ is a root leaf, which contradicts the fact that every leaf has finite depth.

(b) If a leaf $U$ touches the origin, then $N(U)$ touches $N(0)=\infty$, so $N(U)$ is a root leaf by (a), and $U$ is a root leaf or one of the $V_{s,k}$. To see that all of these do touch the origin, write, near $0$,

```math
N(z) = \frac{1}{n\,h(z)^{n-1}}, \qquad h(z) = z\,\big(1+(n-1)z^n\big)^{-1/(n-1)},
```

where $h$ is a conformal map near $0$ with $h(0)=0$ and $h'(0)=1$. Then $N(z)\in L_k$ with $\vert N(z)\vert$ large exactly when $h(z)$ lies on one of the $n-1$ short segments $e^{i\theta}(0,\varepsilon)$ with $(n-1)\theta \equiv -2\pi k/n \pmod{2\pi}$. Letting $k$ vary, these are the segments in the directions $\theta_j = 2\pi j/(n(n-1))$, and the one with index $j$ belongs to the colour $k\equiv -j \pmod n$. Their preimages under $h$ are smooth arcs $c_j$ that leave the origin in the same directions. The arc $c_j$ with $j = s(n-1)$ has direction $2\pi s/n$ and colour $s$: it is the ray $R_s\subset A_s$. The arc with $j = s(n-1)+t$, $1\le t\le n-2$, starts strictly inside $W_s$ and is mapped into $L_k$ with $k = s-t \notin\lbrace s,s+1\rbrace$. So it lies in a leaf that is contained in $W_s$, is mapped onto $A_k$ and is not $A_k$: in $V_{s,k}$. $\blacksquare$

**Proposition 6 (the ring at a junction).** Let $u$ be a word, possibly empty. Exactly $n(n-1)$ leaves touch the junction $p(u)$. Each contains a smooth arc that ends at $p(u)$; the $n(n-1)$ arcs leave $p(u)$ in equally spaced directions, and listing the leaves in the counter-clockwise order of these directions, the leaf in position $j = s(n-1)+t$ ($s\in\mathbb{Z}/n$, $0\le t\le n-2$) is

* for $t = 0$: the leaf with address $\hat u\cdot s$, where $\hat u$ is obtained from $u$ by removing its longest suffix that consists of letters from $\lbrace s-1, s\rbrace$;
* for $1\le t\le n-2$: the leaf with address $us\cdot(s-t)$.

We call the first kind the *old* leaves at $p(u)$ and the second kind the *new* ones. So, counter-clockwise: the old leaf of colour 0, then $n-2$ new leaves with addresses $u0\cdot k$; the old leaf of colour 1, then $n-2$ new leaves $u1\cdot k$; and so on. For the origin ($u=\varnothing$) the old leaves are the root leaves and this is Lemma 5(b).

*Proof.* Let $m$ be the length of $u$. The map $G_u$ is conformal on $\Omega$, sends $0$ to $p(u)$, and satisfies $N^m\circ G_u = \mathrm{id}$. So there are neighbourhoods $D$ of $p(u)$ and $D'\subset\Omega$ of $0$ such that $N^m : D\to D'$ is a conformal bijection with inverse $G_u$.

Let $U$ be a leaf that touches $p(u)$. Then $V = N^m(U)$ is a leaf that touches $0$, so it is one of the $n(n-1)$ leaves of Lemma 5(b). The set $V\cap\Omega$ is connected: it is $V$ itself if $V$ is not a root leaf, and for $V = A_s$ it is $A_s\setminus L_s = \varphi_s^{-1}(\mathbb{D}\setminus[0,1))$ by Lemma 1. Hence $G_u(V\cap\Omega)$ is connected and lies in a single leaf $U_V$. Every point $z\in U\cap D$ satisfies $z = G_u(N^m(z))\in G_u(V\cap\Omega)$, so $U = U_V$. Conversely each $U_V$ touches $p(u)$, because it contains the arc $G_u(c_j)$, where $c_j\subset V$ is the arc of Lemma 5(b); and $U_V\ne U_{V'}$ for $V\neq V'$ because $N^m(U_V) = V$. So exactly $n(n-1)$ leaves touch $p(u)$, and since $G_u$ is conformal near $0$, the arcs $G_u(c_j)$ leave $p(u)$ in equally spaced directions, in the same cyclic order as the $c_j$ leave $0$.

It remains to name $U_V$. If $V = V_{s,k}$ with $k = s-t$, then $U_V = G_u(V_{s,k})$, which by the main step of the proof of Theorem 4, applied $m$ times, is the leaf with address $us\cdot k$. If $V = A_s$, write $u = \hat u v$ with $v$ the longest suffix of $u$ in the letters $s-1$ and $s$. By Lemma 3(b), $g_i(A_s\setminus L_s)\subset A_s\cap W_i\subset A_s\setminus L_s$ for $i\in\lbrace s-1,s\rbrace$, so $G_v(A_s\setminus L_s)\subset A_s$. If $\hat u$ is empty, $U_V = A_s$. Otherwise the last letter $i$ of $\hat u$ is not in $\lbrace s-1,s\rbrace$, so $g_i(A_s\setminus L_s)\subset V_{i,s}$ by Lemma 3(c), and applying the remaining branches gives the leaf with address $\hat u\cdot s$. $\blacksquare$

Reading the proposition from the point of view of one leaf gives the picture promised in the introduction.

**Corollary 7 (lenses and the junction tree).**

**(a)** A leaf with address $us\cdot k$ touches the junction $p(u)$, which we call its **stem**, and the junction $p(us)$, its **tip**. So every leaf that is not a root leaf joins a junction to one of its children.

**(b)** For every junction $p(u)$ and every $s$, exactly $n-2$ leaves have stem $p(u)$ and tip $p(us)$: the leaves $us\cdot k$ with $k\notin\lbrace s,s+1\rbrace$.

**(c)** The junctions touched by the leaf $x\cdot k$ are its stem (if it is not a root leaf) and the junctions $p(xw)$ where $w$ runs through all words in the two letters $k-1$ and $k$. In particular the root leaf $A_k$ touches exactly the junctions whose names use only the letters $k-1$ and $k$.

**(d)** $N$ maps the leaf $us\cdot k$, which joins $p(u)$ to $p(us)$, onto the leaf $\sigma(us)\cdot k$. If $u\ne\varnothing$ this is the leaf that joins $p(\sigma u)$ to $p(\sigma(us))$, and if $u = \varnothing$ it is the root leaf $A_k$.

*Proof.* A leaf touches $p(y)$ exactly when it occurs in the ring of Proposition 6 at $p(y)$. The leaf $x\cdot k$ with $x = us$ occurs as a new leaf exactly at $y = u$. It occurs as the old leaf of colour $k$ at $p(y)$ exactly when $\hat y = x$, that is, when $y = xw$ with $w$ a word in the letters $k-1$, $k$ (note that the last letter $s$ of $x$ is not one of these, by Theorem 4(iii)). This proves (a), (b), (c); and (d) is Theorem 4(i). $\blacksquare$

![Figure 3](figures/fig3_junction_tree.png)

**Figure 3.** The junction tree. Left: $n=3$, one lens per edge. Right: $n=5$, three lenses per edge.

So here is how to read an address from the picture, with no iteration:

> Start at the origin and walk to the leaf through the junction tree. At each junction, the bundle of $n-2$ lenses that follows the old leaf of colour $s$ (counter-clockwise) leads to child $s$; write down $s$. When you arrive, write down the colour of the leaf.
>
> Newton's map deletes the first step of the walk.

At the origin the old leaves are the root leaves, so the first symbol is simply the wedge. At a junction you have just walked into, the lens you arrived through is old; going round counter-clockwise from it the colours go down by one from each leaf to the next, and every $(n-1)$-st leaf is old.

**The case $n=3$.** Here each edge of the tree carries a single lens, and by Theorem 4(iii) its colour is forced: $k = s-1$. So for $n=3$ the wedge symbols of an address are just *the colours of the lenses along the walk from the origin, each plus one*, and the final symbol repeats the colour of the last lens. For example the lens $012\cdot1$ is reached through the lenses $0\cdot2$, $01\cdot0$, $012\cdot1$, of colours $2, 0, 1$.

**What a junction looks like.** The $n(n-1)$ leaves that touch a junction do not fill a neighbourhood of it. Between consecutive ones there are infinitely many smaller leaves that accumulate at the junction without touching it; they are the chains of small leaves that run into the centre of the zoom in Figure 1. In a suitable local coordinate the picture near a junction is invariant under rescaling by the factor $(n/(n-1))^{1/(n-1)}$, because $\infty$ is a repelling fixed point of $N$ with multiplier $n/(n-1)$ and $N$ is $(n-1)$-to-one at the origin. We use this only to choose the radii in the numerical check of Proposition 6.

## 6. Inside a leaf: the itinerary in binary

**Internal coordinates.** By (F3) and Lemma 1 the root leaf $A_k$ carries the Böttcher coordinate $\varphi_k: A_k\to\mathbb{D}$, in which $N$ is $\varphi\mapsto\varphi^2$, the ray $L_k$ is the radius $[0,1)$ and the segment $\rho_k\cdot(0,1]$ is the radius $(-1,0]$. The diameter cuts the disc into two half-discs, and $R_k$ cuts $A_k$ into $A_k\cap W_k$ and $A_k\cap W_{k-1}$. Because $\varphi_k$ preserves orientation and $\varphi_k'(\rho_k) = (n-1)/(2\rho_k)$,

```math
\varphi_k(A_k\cap W_k) = \lbrace \varphi\in\mathbb{D} : \operatorname{Im}\varphi \gt 0\rbrace, \qquad
\varphi_k(A_k\cap W_{k-1}) = \lbrace \varphi\in\mathbb{D} : \operatorname{Im}\varphi \lt 0\rbrace .
```

If $U$ is a leaf of depth $d$ and colour $k$, then $\varphi_U = \varphi_k\circ N^d$ is a conformal isomorphism from $U$ onto $\mathbb{D}$ by Theorem 4(v). The **internal angle** of $z\in U$ is $\theta(z) = \arg\varphi_U(z)/2\pi$, a number modulo 1, measured in turns. The **internal ray** of angle $\theta$ is the set of points of $U$ with that internal angle. In these coordinates $N$ does nothing at all until the leaf has become a root leaf, and then it squares:

```math
\big(s_0s_1\cdots s_{d-1}\cdot k,\ \varphi\big)\ \longmapsto\ \big(s_1\cdots s_{d-1}\cdot k,\ \varphi\big)\quad(d\ge1), \qquad\qquad \big(k,\ \varphi\big)\ \longmapsto\ \big(k,\ \varphi^2\big).
```

**Proposition 8 (the itinerary in binary).** Let $z$ be a point of the leaf with address $s_0\cdots s_{d-1}\cdot k$, with internal angle $\theta = 0.b_1b_2b_3\dots$ in binary, and suppose $\theta$ is not of the form $p/2^m$. Then the wedge itinerary of $z$ is

```math
s_0,\ s_1,\ \dots,\ s_{d-1},\ k-b_1,\ k-b_2,\ k-b_3,\ \dots
```

That is: first the address of its leaf, and then the binary digits of its internal angle, with the digit 0 written as $k$ and the digit 1 written as $k-1$.

*Proof.* The first $d$ symbols are the address by definition. The point $N^{d+j}(z)$ lies in $A_k$ and has internal angle $2^j\theta$. It lies in $W_k$ if $2^j\theta \bmod 1\in(0,\tfrac12)$, that is if $b_{j+1} = 0$, and in $W_{k-1}$ if $2^j\theta\bmod 1\in(\tfrac12,1)$, that is if $b_{j+1}=1$. $\blacksquare$

So the complete itinerary of a point is an infinite word, and $N$ acts on it by deleting the first letter, forever. The address is its beginning; the rest is a binary expansion.

**Proposition 9 (dyadic rays land on junctions).** Consider the leaf with address $x\cdot k$, where $x$ may be empty. Let $b_1,\dots,b_m\in\lbrace0,1\rbrace$ and $w = w_1\cdots w_m$ with $w_i = k-b_i$. Then $G_{xw}$ maps the segment $\rho_k\cdot(0,1)$ onto the internal ray of angle $0.b_1\cdots b_m1$ of that leaf, and this ray lands on the junction $p(xw)$. In particular the ray of angle $\tfrac12$ lands on the tip of the leaf (on the origin, for a root leaf). The ray of angle $0$ lands on $\infty$ if the leaf is a root leaf, and on the stem of the leaf otherwise.

*Proof.* In $A_k$ the segment $\rho_k\cdot(0,1)$ is the ray of angle $\tfrac12$, and it ends at $0 = p(\varnothing)$. For $i\in\lbrace k-1,k\rbrace$ the branch $g_i$ maps $A_k\setminus L_k$ into $A_k\cap W_i$ (Lemma 3(b)) and $\varphi_k(g_i(z))^2 = \varphi_k(z)$. By the description of the two halves of $A_k$ above, $g_k$ sends the ray of angle $\theta\in(0,1)$ onto the ray of angle $\theta/2$ and $g_{k-1}$ sends it onto the ray of angle $(\theta+1)/2$; in binary, $g_{k-b}$ puts the digit $b$ in front. So $G_w(\rho_k\cdot(0,1))$ is the ray of angle $0.b_1\cdots b_m1$ in $A_k$, and since $G_w$ is continuous at $0\in\Omega$, the ray lands on $G_w(0) = p(w)$.

If $x = us$ is not empty, then $G_x$ maps $A_k\setminus L_k$ conformally onto the leaf $x\cdot k$ with its centre and its ray of angle 0 removed, and $\varphi_{x\cdot k}\circ G_x = \varphi_k$ there. So $G_x$ carries rays to rays of the same angle and landing points to landing points, and $G_x(p(w)) = p(xw)$. Finally, the centre and the ray of angle 0 of $V_{s,k}$ form the arc $g_s(L_k)$, which ends at the origin by Lemma 5(b); its image under $G_u$ is the corresponding arc of the leaf $us\cdot k$ and ends at $G_u(0)=p(u)$. $\blacksquare$

![Figure 4](figures/fig4_internal_rays.png)

**Figure 4.** Internal rays for $n=3$ in the root leaf 0 and in the lens $0\cdot2$, and the junctions they land on.

Comparing with Corollary 7(c): the junctions on the rim of a leaf are exactly the landing points of its rays with angles $p/2^m$, and *the name of a rim junction is its internal angle written in binary* (after the name of the leaf, with $k$ for 0 and $k-1$ for 1). For the root leaf 0 of $z^3-1$, for instance, the ray of angle $3/8 = 0.011$ lands on the junction $02$.

Two remarks.

* **The stem-to-tip curve.** The rays of angle 0 and $\tfrac12$ of a lens together form a curve from its stem through its centre to its tip, its *midrib*. The midribs are the edges drawn in Figure 3.
* **Where the shift comes from.** On the rim of a root leaf, $N$ is the angle-doubling map $\theta\mapsto2\theta$, whose action on binary expansions is the most familiar left shift there is. The addresses extend that shift from the rim of one leaf to the whole picture: the wedges do for the plane what the two half-discs do for the disc.

## 7. Other values of n, and remarks

![Figure 5](figures/fig5_addresses_n4_n5.png)

**Figure 5.** The same addresses for $n=4$ and $n=5$.

**General $n$.** Nothing in Sections 3 to 6 depends on $n$ beyond $n\ge3$. What changes with $n$ is the number $n-2$ of lenses in a bundle and their colours: in wedge $s$, and more generally in the bundle that leads to child $s$ of any junction, the colours are $s-1, s-2, \dots, s+2$ counter-clockwise, all colours except the two that bound the wedge.

**$n=2$.** For $z^2-1$ the two root leaves are the half-planes $\operatorname{Re} z \gt 0$ and $\operatorname{Re} z \lt 0$, there are no other leaves, and the Julia set is the imaginary axis. The wedges are the upper and lower half-planes and Lemma 2 still holds, but there is nothing to address.

**The Julia set.** A point of the Julia set that is not a junction also has an infinite itinerary, since the wedge borders lie in the Fatou set. We have not studied the coding of the Julia set by itineraries here. One would expect it to present the Julia set as a quotient of the full shift on $n$ symbols. Questions of this kind are much harder for general Newton maps; for cubic ones see [[R]](#references).

**Shape of the leaves.** We have used the word "lens" for a leaf with a distinguished stem and tip. We have not proved that the leaves are Jordan domains, although the pictures leave little doubt. Corollary 7 and Proposition 9 are formulated so as not to need it.

**Other polynomials.** The channel diagram and the Newton graph exist for every polynomial [[HSS]](#references), [[DMRS]](#references). What is special about $z^n-1$ is that the only critical point outside the roots is the origin and it goes straight to $\infty$. As a result a single cut along the rays through the roots produces pieces (the wedges) on which $N$ is one-to-one, with borders inside the root leaves.

## 8. Numerical checks

Every statement above was tested with the code in this repository. The checks are run, with explanations, in [notebooks/03_numerical_checks.ipynb](notebooks/03_numerical_checks.ipynb), and from the command line by `python newton_leaves.py verify`.

| # | Statement | Test | Size | Result |
|---|-----------|------|------|--------|
| 1 | Lemma 2: each wedge is a copy of the slit plane | the preimages of a target $w$ are the roots of $(n-1)z^n - nwz^{n-1}+1$; random targets with moduli spread over four orders of magnitude, and targets on the slits | 20,000 random targets and 4,000 targets on the slits for each $n=3,\dots,8$ | always one preimage in each wedge; for a target on the slit from root $k$, always two preimages on the ray through root $k$ and one in each wedge not next to that ray |
| 2 | Theorem 4: words and leaves correspond | the complete tree of preimages of each root, with the itinerary of every point of it | $n=3$ to depth 7 (1093 leaves per root), $n=4$ to depth 6 (2730), $n=5$ to depth 5 (2343), $n=6$ to depth 4 (1036) | $(n-2)n^{d-1}$ leaves per root at each depth; all itineraries different and admissible; `address(centre(w)) == w` for all 1704 words of depth $\le 3$ |
| 3 | Theorem 4 on pixels | neighbouring pixels of one colour with different addresses must be separated by another colour; `address(N(z))` must be the shifted address | 800 pixel pairs and 3000 random points for each $n=3,4,5$ | 2400 of 2400 pairs separated; 9000 of 9000 points |
| 4 | Proposition 6: the ring at a junction | the leaves that occur on each of nine concentric circles around the junction, read counter-clockwise | 99 junctions ($n=3$: names up to length 3; $n=4,5$: up to 2; $n=6$: up to 1) | exactly the predicted $n(n-1)$ leaves in the predicted order, at all 99 |
| 5 | Proposition 8: binary itinerary | internal angle computed by integrating $d\log\varphi$ along a segment (no wedges involved), compared with the digits read off the itinerary | 120 points in 10 leaves, 656 binary digits | no disagreement |
| 6 | Proposition 9: dyadic rays | the curves $G_{xw}(\rho_k\cdot(0,1))$ must stay in their leaf and have the predicted internal angle, computed as in check 5 | 360 rays in 24 leaves ($n=3,4,5$) | all inside; largest angle error $5\times10^{-10}$ turns |

Two comments on what such checks can and cannot do. Check 2 is exhaustive up to the stated depth: it enumerates *all* leaves by their centres, so it would detect two leaves with the same address or a leaf with an inadmissible one. Checks 3 to 6 sample. In check 5 only about five binary digits of each point can be read off its itinerary in floating point, because after that the orbit has reached the root to machine precision.

## 9. Code

| File | What it is |
|------|------------|
| [`newton_leaves.py`](newton_leaves.py) | The module: the map and its inverse branches, addresses, centres, junctions, rings, internal rays and angles, a fast per-pixel leaf finder, drawing helpers, and the checks of Section 8. Needs only `numpy` and `matplotlib`. |
| [`notebooks/01_addresses_and_the_shift.ipynb`](notebooks/01_addresses_and_the_shift.ipynb) | Sections 2 to 4 by computation: wedges, itineraries, addresses, the shift, which words occur. |
| [`notebooks/02_junctions_lenses_and_veins.ipynb`](notebooks/02_junctions_lenses_and_veins.ipynb) | Sections 5 and 6: junctions, rings, the junction tree, internal angles and rays. |
| [`notebooks/03_numerical_checks.ipynb`](notebooks/03_numerical_checks.ipynb) | The six checks of Section 8. |
| [`make_figures.py`](make_figures.py) | Regenerates the five figures of this paper. |

A quick way to try the addresses on your own points:

```
python newton_leaves.py address 3 0.31 0.52
```

prints the address of the leaf through $0.31+0.52i$ for $n=3$ and follows it to its root leaf.

## 10. About this note

Some time ago the author completed a project on the dynamics of Newton's method for $z^n-1$ and found, after many computer experiments, a way to label the leaves of the fractal so that passing from a leaf to its image is a left shift of the label. In December 2026 he described the phenomenon in two paragraphs to Claude, an AI model made by Anthropic, without the labelling itself, and asked whether it could be rediscovered from so little.

This note is what came out of that conversation. The wedge itineraries, the statements and proofs, the numerical checks, the figures and the code were produced by Claude. The original labelling is not reproduced here, and the two have not been compared. Any labelling on which $N$ acts as a pure left shift is an itinerary with respect to some division of the leaves into classes on which $N$ is one-to-one, and the wedges are the natural such division, so one would expect the two to agree up to the names of the symbols.

This is an informal note and has not been refereed. The arguments are short enough to be checked by hand, and corrections are welcome.

## References

* **[DMRS]** K. Drach, Y. Mikulich, J. Rückert, D. Schleicher, *A combinatorial classification of postcritically fixed Newton maps*, Ergodic Theory and Dynamical Systems (published online 2018). [arXiv:1010.5280](https://arxiv.org/abs/1010.5280)
* **[HSS]** J. Hubbard, D. Schleicher, S. Sutherland, *How to find all roots of complex polynomials by Newton's method*, Inventiones Mathematicae 146 (2001), 1–33.
* **[LMS1]** R. Lodge, Y. Mikulich, D. Schleicher, *Combinatorial properties of Newton maps*. [arXiv:1510.02761](https://arxiv.org/abs/1510.02761)
* **[LMS2]** R. Lodge, Y. Mikulich, D. Schleicher, *A classification of postcritically finite Newton maps*. [arXiv:1510.02771](https://arxiv.org/abs/1510.02771)
* **[M]** J. Milnor, *Dynamics in One Complex Variable*, third edition, Princeton University Press, 2006.
* **[R]** P. Roesch, *On local connectivity for the Julia set of rational maps: Newton's famous example*, Annals of Mathematics 168 (2008), 127–174.
