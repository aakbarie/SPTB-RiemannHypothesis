# Fourth-order mixed loops and collective inverse-witness contraction

Research supplement, December 25, 2026. Builds on [the automorphic extension](RESEARCH_DRAFT.md) and [the iterated inverse bridge](NEAR_DIAGONAL_BRIDGE.md).

**Status:** an unconditional amplification theorem reducing the growing-order moment to a sharpened fourth-order estimate; an exact arithmetic loop calculation and a coherent-sector obstruction. The signed fourth-order estimate is still open. No claim of GRH or of a new theorem about zero locations.

## 1. What the actual Bridge Functor supplies

The construction in [Witness Functors, Appendix A](../paper_witness/main.tex) retains the group-valued holonomy, rather than treating scalar cost as additive. Parallel paths define the loop in the groupoid of refinements. The path-lift is compositional; an endpoint-exact phase is flat, and simultaneous transport of phase frames preserves the bridge-conditioned witness. The arithmetic identities below implement that construction. They do not assume that flatness implies phase separation or cancellation.

Write
$$
X=N/k,\quad k=\lfloor\log N\rfloor,\quad
U=e^{(1-k^{-2})X},\quad
V=e^{(1/k+1/k^2)N+3\sqrt N},\quad T=e^{\sqrt N}.
$$
Here $\log V=X+o(X)$, $\log T=o(X)$, and the logarithmic bandwidth
$$
B=\log(V/U)=O(N/k^2+\sqrt N)=o(X)
$$
has $\log(1+B)=o(X)$. Let $m=m_\pi$ denote the inverse finite Euler coefficients. The one-factor witness is the finite polynomial
$$
D(t)=\sum_{U<n\le V}\frac{m(n)}{\sqrt n}e^{-it\log n},
\qquad A=\sum_{U<n\le V}\frac{|m(n)|}{\sqrt n}.
$$
For a fixed automorphic representation the absolute convergence at $3/2$ used in the previous supplement implies
$$
A\le V\sum_n |m(n)|n^{-3/2}=e^{O(X)}.
$$
Define the unnormalized Gaussian moment
$$
M_{2j}(R)=\int_{\mathbb R} e^{-t^2/(2R^2)}|D(t)|^{2j}\,dt.
$$
The sufficient inverse-only target (B11) in the previous supplement follows from $M_{2k}(\sqrt2 T)\le e^{o(N)}$; Section 3 gives the exact smoothing argument.

## 2. Amplification theorem: fourth order controls growing order

The crucial additional arithmetic geometry is the finite logarithmic frequency band. This gives a deterministic amplitude bound, not an independence assumption.

**Theorem 1.** For every finite polynomial $D$ above, every $R>0$, and integer $k\ge2$, put $S=\sqrt k R$. Then
$$
\boxed{
M_{2k}(R)\le 2\sqrt\pi R
\left[
\sqrt{\frac{B+1}{\pi}}\,M_4(S)^{1/2}
+A^2\operatorname{erfc}(S)
\right]^k .
} \tag{C1}
$$

**Proof.** Set
$$
F(t)=e^{-t^2/(4S^2)}e^{2it\log U}D(t)^2.
$$
With $\widehat F(\xi)=\int F(t)e^{-it\xi}dt$, the Fourier transform is a finite sum of Gaussians:
$$
\widehat F(\xi)=2\sqrt\pi S
\sum_{a,b\in(U,V]}\frac{m(a)m(b)}{\sqrt{ab}}
e^{-S^2(\xi+\log(ab/U^2))^2}.
$$
Every center lies in $[-2B,0]$. By Fourier inversion, split the integral into $I=[-2B-1,1]$ and its complement. Cauchy--Schwarz and Plancherel give
$$
\frac1{2\pi}\int_I|\widehat F(\xi)|d\xi
\le\sqrt{\frac{B+1}{\pi}}\|F\|_2
=\sqrt{\frac{B+1}{\pi}}M_4(S)^{1/2}.
$$
Outside $I$, the distance from every Gaussian center is at least 1. Termwise integration gives
$$
\frac1{2\pi}\int_{\mathbb R\setminus I}|\widehat F(\xi)|d\xi
\le A^2\operatorname{erfc}(S),
\qquad
\operatorname{erfc}(S)=\frac2{\sqrt\pi}\int_S^\infty e^{-u^2}du.
$$
This proves the bound in brackets for $\|F\|_\infty$. Now $S^2=kR^2$ gives the exact identity
$$
e^{-t^2/(2R^2)}|D(t)|^{2k}
=e^{-t^2/(4R^2)}|F(t)|^k.
$$
Integration proves (C1). $\square$

**Corollary 2.** For $R=\sqrt2 T$ and $S=\sqrt{2k}T$,
$$
M_4(S)\le e^{o(X)}
\quad\Longrightarrow\quad
M_{2k}(R)\le e^{o(N)}. \tag{C2}
$$
Indeed, $A^2\operatorname{erfc}(S)$ is exponentially negligible, $\log R=o(X)$ and $\log(1+B)=o(X)$. The quantity in brackets in (C1) is bounded above by $e^{o(X)}$, and $kX=N$. In rate form,
$$
\limsup_N\frac{\log(1+M_{2k}(R))}{N}
\le \tfrac12\limsup_N\frac{\log(1+M_4(S))}{X}. \tag{C3}
$$

This is a genuine growing-depth contraction implication. The needed fourth-order rate is at the **single-factor scale $X=N/k$**, not at the total-product scale $N$. The earlier low-Hamming-distance bound $e^{o(N)}$ is insufficient to establish it. No repeated Cauchy--Schwarz across $k$ variables, stochastic independence, or uniform bounds for all mixed moments are needed.

For completeness, a second-moment variant is also exact: using $e^{-t^2/(4S_2^2)}e^{it\log U}D(t)$ with $S_2=\sqrt{2k}R$ gives
$$
M_{2k}(R)\le 2\sqrt\pi R
\left[
\sqrt{\frac{B+2}{2\pi}}\,M_2(S_2)^{1/2}
+A\operatorname{erfc}(S_2)
\right]^{2k}. \tag{C4}
$$
The support band is $[-B,0]$ enlarged by 1 on each side. Thus the fourth-moment approach is not intrinsically necessary; its advantage here is that it exposes the four-witness mixed-loop geometry explicitly. No assertion of necessity of either sufficient estimate for GRH is made.

At a fixed Gaussian width, Hölder in the normalized Gaussian measure gives
$$
\frac{M_4(R)}{\sqrt{2\pi}R}
\le\left(\frac{M_{2k}(R)}{\sqrt{2\pi}R}\right)^{2/k}.
$$
Taken together, the bounds connect fourth and growing moments with slightly enlarged observation widths. This is more than the log-convexity of arbitrary moments: the frequency bound gives the reverse amplification.

## 3. Verify that the amplification closes the previous sufficient target

This step must preserve the original window, not silently replace it by an unrestricted product polynomial.

Let $P_{k,U}=(m\mathbf 1_{n>U})^{*k}$ and $H=e^{N/k^2+3\sqrt N}$, as in (B9) of the previous supplement. Every $d_i$ appearing in a retained product $h\prod_i d_i\in W_N$ with $h\ge1$ and $d_i>U$ satisfies $d_i\le V$ by the logarithmic product budget. Hence the coefficients of $D(t)^k$ agree with $P_{k,U}(n)n^{-1/2-it}$ for all retained products.

For $x_l=N+l/N^2$, define the *full* smoothed witness of the finite polynomial:
$$
Q_h(x_l,t)=\frac1{2\pi}\int_{\mathbb R}e^{-u^2}e^{iu(x_l-\log h)}D(t+u)^k\,du.
$$
The Fourier inversion $K(y)=(2\pi)^{-1}\int e^{-u^2}e^{iuy}du$ establishes the expression term by term. With $\|f\|_T^2=\int e^{-t^2/(2T^2)}|f(t)|^2dt$, the shift inequality $(v-u)^2\ge v^2/2-u^2$ yields
$$
\|D(\cdot+u)^k\|_T
\le e^{u^2/(4T^2)} M_{2k}(\sqrt2T)^{1/2}.
$$
Minkowski therefore gives $\|Q_h\|_T\le C M_{2k}(\sqrt2T)^{1/2}$ for $T\ge1$, uniformly in $h,l$.

To restrict back to $h n\in W_N$, use $\sum |(m\mathbf 1_{U<n\le V})^{*k}(n)|n^{-3/2}\le C_\pi^k$ and, outside that window,
$$
nK(x_l-\log(hn))\le h^{-1}e^{-5N/4+O(\sqrt N)}.
$$
The discarded weighted norm is $e^{-5N/4+o(N)}$. Thus (C2) yields (B11), uniformly over $h\le H$, including the polynomial sample count. By (B9)--(B10) and the balanced reduction this would supply the required subexponential energy and zero displacement zero in the entire automorphic setting of the extension.

The implication is rigorous with the analytic hypotheses of that extension. **The antecedent $M_4(\sqrt{2k}T)\le e^{o(X)}$ has not been proved.** The pole-bearing case is still outside the present argument.

## 4. Exact four-witness mixed-loop identity

Expand $M_4(S)$ or, equivalently, the squared norm of $D^2$:
$$
\frac{M_4(S)}{\sqrt{2\pi}S}
=\sum_{a,b,c,d\in(U,V]}
\frac{m(a)m(b)\overline{m(c)m(d)}}{\sqrt{abcd}}
\exp\left[-\frac{S^2}{2}\log^2\left(\frac{ab}{cd}\right)\right].
\tag{C5}
$$
In particular its phase is precisely the comparison between the two composed histories $(a,b)$ and $(c,d)$, with logarithmic displacement $\log(ab/cd)$. Closed paths are comparisons of parallel refinement paths; a directed monotone refinement path does not itself form a loop.

For GL(1), take a fixed nonprincipal primitive character $\chi$ modulo $q$, so $m(n)=\mu(n)\chi(n)$. On the support, write
$$
z(n,t)=\lambda(n)\chi(n)e^{-it\log n},
\qquad \lambda(n)=(-1)^{\Omega(n)}.
$$
The phase extends completely multiplicatively to all integers coprime to $q$. On squarefree supports it equals the actual normalized inverse coefficient phase. The Gaussian-averaged four-witness phase is exactly
$$
\mathbb E_{t\sim N(0,S^2)}
[z(a,t)z(b,t)\overline{z(c,t)z(d,t)}]
=\lambda(ab)\chi(ab)\overline{\lambda(cd)\chi(cd)}
e^{-S^2\log^2(ab/cd)/2}. \tag{C6}
$$
Here all four integers are on the squarefree support. This is **not** a factorization into independent expectations.

### 4.1 Closed multiplicative mixed loops are flat

Take $n,r,s$ squarefree, pairwise coprime and coprime to $q$. Directly from multiplicativity,
$$
z(n,t)z(nrs,t)\overline{z(nr,t)z(ns,t)}=1. \tag{C7}
$$
This is the four-corner rectangle on two successive divisor refinements. The adjoining of more multiplicative cuts does not introduce curvature on such a rectangle: every parallel factorization path with the same product carries the same endpoint phase. In particular (C6) equals 1 when $ab=cd$.

More generally for any scalar phases $z_v\in U(1)$, the comparison kernel $z_v\overline{z_w}$ has every cyclic product equal to 1. The Gaussian Gram matrix on arbitrary histories, with entries $e^{-S^2(y_v-y_w)^2/2}$, is transformed by diagonal unitary conjugation when phases are included. Its eigenvalues and all closed-cycle phase products cannot distinguish phases from the all-positive gauge. This *does not* make the measured amplitude gauge irrelevant: the external coarsening functional must also transform in a gauge change.

Thus the closed-loop identities of the existing scalar phase-lift alone cannot yield a phase-sensitive bound on the projected witness. Distinct arithmetic products in the same finite-resolution cell are not equal endpoints. Their near comparisons are exactly the terms that still require a signed arithmetic estimate.

### 4.2 Diagonal and far fourth-order terms are independently controlled

Let $f=m\mathbf 1_{U<n\le V}$ and $r=f*f$. Regroup (C5) by products:
$$
\frac{M_4(S)}{\sqrt{2\pi}S}
=\sum_{u,v}\frac{r(u)\overline{r(v)}}{\sqrt{uv}}
e^{-S^2\log^2(u/v)/2}. \tag{C8}
$$
For every $\epsilon>0$, the Rankin--Selberg inverse coefficient bound of the previous supplement and divisor Cauchy--Schwarz yield $\sum|r(u)|^2u^{-1-\epsilon}\le C_{\pi,\epsilon}$ uniformly in $U,V$. With $u\le V^2$, this gives $\sum|r(u)|^2/u\le e^{o(X)}$. The factor $\sqrt{2\pi}S$ is also $e^{o(X)}$.

The total absolute mass is at most $A^4\le e^{4X+o(X)}$ using $A\le C_\pi V$. Put $\Delta_4=4\sqrt X/S$. For $|\log(u/v)|\ge\Delta_4$, the Gaussian factor is at most $e^{-8X}$, so this remote contribution is $e^{-4X+o(X)}$ even including the Gaussian prefactor.

Consequently the only remaining fourth-order estimate is
$$
\boxed{
\left[\sqrt{2\pi}S\Re
\sum_{0<|\log(u/v)|<\Delta_4}
\frac{r(u)\overline{r(v)}}{\sqrt{uv}}e^{-S^2\log^2(u/v)/2}
\right]_+ \le e^{o(X)} .
} \tag{C9}
$$
The nonnegative moment differs from the signed near sum by an $e^{o(X)}$ error, so (C9) is equivalent to the fourth-moment target at this scale. It is a two-product, four-inverse-factor correlation, not the original growing-order target. The fourth-order amplification (C1) proves that (C9) would be enough for collective contraction.

## 5. An obstruction using actual inverse coefficients

It is important to rule out a deceptively strong loop-by-loop assertion. The previous supplement used artificial coherent weights as a stress test. Here a coherent sector exists among the **actual** Dirichlet inverse coefficients.

Take $P=e^X$ and the primes in $[P,2P]$, which lie inside $(U,V]$ for large $N$. By the prime number theorem their count is $e^{X-o(X)}$. Exclude the fixed conductor primes. Divide the logarithmic interval into $O(1+S)$ bins of width at most $1/(10S)$ and then subdivide by the finitely many values of $\chi(p)$. Since $\log S=o(X)$, at least one resulting set $J$ contains $e^{X-o(X)}$ primes with the same character value and almost the same logarithm.

On this subset, $m(p)=-\chi(p)$ is one fixed unit phase. Define its actual restricted witness
$$
D_J(t)=\sum_{p\in J}\frac{-\chi(p)}{\sqrt p}e^{-it\log p}.
$$
For every $|t|\le S$, the phases have angular spread at most $1/10$. After rotation by the reference phase,
$$
|D_J(t)|\ge\cos(1/10)\frac{|J|}{\sqrt{2P}}
=e^{X/2-o(X)}. \tag{C10}
$$
In particular
$$
\int_{-S}^{S} e^{-t^2/(2S^2)}|D_J(t)|^4dt\ge e^{2X-o(X)}.
$$
All four-term products in this sector have near-equal logarithms; the intrinsic phase comparison in (C6) is +1 apart from the positive Gaussian factor. Even actual arithmetic phase assignments therefore admit exponentially coherent mixed loops on a restricted sector. The analogous growing-order moment on $|t|\le T$ is at least $e^{N-o(N)}$.

This is **not** a lower bound for the full signed moment: the other inverse coefficients can cancel the sector. It proves that a bound on the absolute near-diagonal terms, a termwise holonomy gap, or an asserted contraction stable under arbitrary refinement into subfamilies cannot be the route to (C9).

A useful quantitative necessary consequence of (C9) is obtained by writing $D=D_J+D_{J^c}$. In the weighted $L^4$ norm at width $S$,
$$
\frac{\|D_{J^c}+D_J\|_{L^4(w_S)}}{\|D_J\|_{L^4(w_S)}}
\le e^{-X/2+o(X)}. \tag{C11}
$$
The complement must cancel this coherent sector to exponentially small relative error in that norm. There is no justification for treating the sector and its complement as independent.

## 6. A concrete independent bridge certificate to seek

For the real-character case, let $D$ have positive and negative inverse coefficients on the squarefree support. Write $x_n=\log n$, $w_n=1/\sqrt n$, and let $\gamma_{ij}\ge0$ transport positive mass at $i$ to negative mass at $j$ without exceeding either available mass. Define total unmatched absolute mass $E_0$ and logarithmic transport cost $E_1=\sum\gamma_{ij}|x_i-x_j|$. This is a *phase-sensitive* bridge between opposite signs, not a closed multiplicative loop.

The exact signed sum decomposes into transported differences plus unmatched terms. Since $|e^{-itx_i}-e^{-itx_j}|\le |t||x_i-x_j|$,
$$
|D(t)|\le E_0+|t|E_1.
$$
Consequently, by Minkowski and the Gaussian fourth moment,
$$
M_4(S)^{1/4}\le(\sqrt{2\pi}S)^{1/4}(E_0+3^{1/4}S E_1). \tag{C12}
$$
An independent construction with $E_0\le e^{o(X)}$ and $E_1\le S^{-1}e^{o(X)}$ would prove the fourth-order contraction and close the collective bound. This is a sufficient certificate, not a claimed construction. For complex characters the analogous transport must combine phases into zero vector sums, not simply pair opposite signs.

The certificate clarifies which extra bridge must be supplied: a cancellation-preserving relation between *different* products, with a quantitative cost at logarithmic resolution $1/S$. Multiplicative path independence within each product proves (C7), not (C12)'s required transport bounds.

### 6.1 The exact bipartition witness for that transport

In fact the optimal one-dimensional transport cost has an exact cut description. Put $a_0=\log U$, $b_0=\log V$ and let
$$
F(y)=\sum_{a_0<x_n\le y}\frac{m(n)}{\sqrt n},
\quad a_0\le y\le b_0.
$$
For a real character these are signed masses. Add a virtual mass $-F(b_0)$ at the right endpoint to balance them. Then their positive and negative mass have equal total, and the minimum absolute-distance transport cost is
$$
\boxed{W_1=\int_{a_0}^{b_0}|F(y)|\,dy.} \tag{C13}
$$
To prove it, each cut $(-\infty,y]\mid(y,\infty)$ forces net flow $F(y)$ across it; total crossing mass is at least $|F(y)|$. Integrating crossing mass over cuts counts the length cost of every transported pair. Matching the ordered positive and negative masses monotonically (by increasing position, splitting masses as needed) attains the bound, since no cut then has flow in both directions. The artificial endpoint accounts only for the unbalanced total. Removing its incident edges leaves unmatched true mass exactly $|F(b_0)|$ and cost no greater than (C13).

Equivalently, for all complex characters without any sign pairing, Stieltjes summation by parts gives the exact open-cut identity
$$
D(t)=e^{-it b_0}F(b_0)+it\int_{a_0}^{b_0}F(y)e^{-ity}\,dy.
$$
Hence (C12) follows directly with $E_0=|F(b_0)|$ and $E_1=\int|F|$. Since $S=e^{o(X)}$, the sufficient certificate is a subexponential cut-discrepancy bound
$$
|F(b_0)|+\int_{a_0}^{b_0}|F(y)|dy\le e^{o(X)}. \tag{C14}
$$
This condition is not established. It is a weighted inverse-coefficient discrepancy statement, stronger than the specific averaged near-correlation target in general. The significance is identifying exactly what the bipartition observer would have to witness: *net signed mass crossing every ordered cut*, rather than summing the phases of already closed loops. The exact transport cost is derived from the family of cuts; it is not an asserted cost quantum or a statistical independence assumption.


## 7. Research outcome

* The forward implication from fourth-order to growing-order rigidity is independent, explicit and quantitative (C1)--(C3).
* The signed fourth-order correlation left to prove is (C9) at the smaller exponent $X=N/k$.
* All same-product closed mixed loops are flat in the GL(1) phase-lift. Actual inverse-coefficient sectors can remain exponentially coherent. Neither abstract compositionality nor counting closed loops proves (C9).
* A new cross-product phase-cancelling bridge, such as the certificate in (C12), is a viable sufficient structure to investigate. Its existence with the needed cost is the hard arithmetic assertion, not an axiom.
* No GRH-derived estimate, independence model, or assertion of random phases has been used. The entire-L scope and the analytic inputs from the preceding supplement remain in force.

The accompanying finite regression tests verify the Gaussian fourth-order expansion, mixed-loop phase identities, both moment amplification inequalities, the disjoint near-pair partition, the coherent sector, and the signed transport inequality. They are not proof of the asymptotic estimate (C9), nor a Lean formalization.

Sources: the [actual phase-lifted Bridge Functor](../paper_witness/main.tex), [Paper III automorphic extension](RESEARCH_DRAFT.md), and [iterated inverse bridge](NEAR_DIAGONAL_BRIDGE.md). The Fourier, Gaussian and Plancherel steps above are proved explicitly; the prime number theorem and the Rankin--Selberg inverse coefficient estimates are the standard arithmetic inputs.
