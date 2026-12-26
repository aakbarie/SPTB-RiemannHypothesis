# Near-diagonal rigidity via iterated inverse Euler bridges

Research supplement to [Paper III: Automorphic extension](RESEARCH_DRAFT.md), December 25, 2026.

**Status:** unconditional reduction, unconditional bounds for low-order interactions, and a remaining collective correlation problem. Not a proof of GRH. All analytic statements below concern a fixed unitary cuspidal automorphic representation whose finite standard L-function is entire; the pole-bearing GL(1) case requires a separate residue analysis. Constants may depend on the fixed representation.

## 1. The question in witness language

Paper III's automorphic extension reduces horizontal zero displacement to the growth of the sampled, Gaussian-twist energy of the arithmetic witness. Its remaining arithmetic estimate (17) is a near-diagonal signed pair correlation. A partition, a phase lift, and a unitary transport do not by themselves bound that correlation: many distinct witnesses can have almost equal logarithmic positions and aligned phases.

The Witness Functor's refinement/coarsening map should therefore retain the *arithmetic origins* of a coefficient, not merely split an already assigned scalar weight. The Bridge Functor should be realized by an actual algebraic transport with an inverse, so that repeated refinement obeys exact composition, rather than an assumed decorrelation law.

The proposed realization is the Euler-product inverse under Dirichlet convolution. It leads to a rigorous hierarchy of increasingly fine arithmetic witnesses.

## 2. The independent arithmetic bridge

Write
$$
L(s)=\sum_{n\ge1}a(n)n^{-s},\qquad
L(s)^{-1}=\sum_{n\ge1}m(n)n^{-s},\qquad
-\frac{L'}L(s)=\sum_{n\ge1}c(n)n^{-s}.
$$
Here $c$ is supported on prime powers, and all identities initially take place in a common absolutely convergent right half-plane (equivalently as formal Dirichlet series). Let $*$ be Dirichlet convolution, $\delta$ its identity, and $g(n)=a(n)\log n$. Then
$$
a*m=\delta,\qquad a*c=g.
$$

For $U>1$ define
$$
M_U(n)=m(n)1_{n\le U},\qquad
b_U=\delta-a*M_U=a*(m-M_U).
$$
The defect $b_U$ vanishes identically at every integer $n\le U$, not merely on average. This is the exact inverse-transport defect caused by imposing the observation cutoff $U$.

**Proposition 1 (iterated inverse bridge).** For every positive integer $k$,
$$
\boxed{
c=c*b_U^{*k}+\sum_{j=1}^k(-1)^{j-1}\binom{k}{j}
 M_U^{*j}*a^{*(j-1)}*g.
} \tag{B1}
$$

**Proof.** Expand $\delta-b_U^{*k}=\delta-(\delta-a*M_U)^{*k}$ by the binomial identity and convolve with $c$. Apply $a*c=g$. No zero-location information enters. The identity belongs to the Vaughan/Heath-Brown class of Dirichlet convolution decompositions; the purpose here is its particular use as an iterated witness bridge. $\square$

Crucially the terms removed in (B1) involve the entire functions
$$
F_j(s)=-L'(s)L(s)^{j-1},
$$
rather than the meromorphic logarithmic derivative. Analytic cancellation in those terms can therefore be proved without assuming the desired zero-free region.

## 3. Eliminate unbalanced bridge components unconditionally

Use the notation of the extension:
$$
K(y)=\frac{e^{-y^2/4}}{2\sqrt\pi},\quad
W_N=\{n:|\log n-N|\le3\sqrt N\},\quad
x_l=N+l/N^2,\quad 0\le l\le J_N=\lfloor N^{3/4}\rfloor.
$$
Choose, for sufficiently large $N$,
$$
k=\lfloor\log N\rfloor,\quad \eta=k^{-2},\quad
U=\exp((1-\eta)N/k),\quad A=4k^2,\quad T=e^{\sqrt N}.
$$
For a sequence $f$, define its sampled witness
$$
S_f(x,\tau)=\sum_{n\in W_N} f(n)n^{-1/2-i\tau}K(x-\log n),
\qquad
\|h\|_T^2=\int_{\mathbb R} e^{-\tau^2/(2T^2)}|h(\tau)|^2d\tau.
$$

**Theorem 2 (balanced reduction).** Let $R_N=c*b_U^{*k}$. Uniformly in the samples $x_l$,
$$
\boxed{\|S_c(x_l,\cdot)-S_{R_N}(x_l,\cdot)\|_T
\le e^{-N+o(N)}.} \tag{B2}
$$
Consequently the logarithmic energy rate of the extension is unchanged on replacing $c$ by $R_N$.

**Proof.** First remove the restriction to $W_N$. The full smoothed witness of each summand of (B1) is
$$
\sum_{d\le U^j} M_U^{*j}(d)d^{-1/2-i\tau}G_j(x-\log d,\tau),
$$
where, for $c_0>1$ sufficiently large,
$$
G_j(y,\tau)=\frac{1}{2\pi i}\int_{(c_0)}
 F_j(s+i\tau)e^{(s-1/2)^2+(s-1/2)y}\,ds.
$$
The identity follows from the inverse Mellin transform of the Gaussian. Shift to $\Re s=1/2-A$. There are no poles, since $F_j$ is entire. Horizontal integrals vanish by Gaussian decay and the polynomial vertical growth on each fixed strip.

For the fixed automorphic representation, the functional equation and Stirling estimates give, uniformly for $A$ sufficiently large and real $v$,
$$
|L(1/2-A+iv)|+|L'(1/2-A+iv)|
\le \exp(C_\pi(A+1)\log(2+A+|v|)).
$$
Indeed the dual Euler series lies in an absolutely convergent region; the conductor factor is $e^{O_\pi(A+1)}$; the archimedean gamma ratios have logarithmic upper bound $O_\pi((A+1)\log(2+A+|v|))$ by Stirling on the positive side and the reflection formula on the negative side (the exponential factors in $|v|$ cancel). Cauchy's estimate on a fixed small disk gives the derivative bound with an enlarged constant. This use of the functional equation is independent of zero location. Hence $F_j$ obeys the same bound with exponent multiplied by $j$.

On the shifted line the Gaussian contributes $e^{A^2-t^2-Ay}$. For $q=O_\pi(k(A+1))$, Gaussian moments give
$$
\|(1+|\tau|)^q\|_T
\le\exp(O((q+1)\log(2+T)+(q+1)\log(2+q))).
$$
This follows by rescaling $\tau=Tz$ and integrating the Gaussian moments; the analogous integral in $t$ against $e^{-t^2}$ has logarithm $O((q+1)\log(2+q))$. Minkowski's inequality, with $2+A+|\tau+t|\le (2+A)(1+|\tau|)(1+|t|)$, therefore gives
$$
\|G_j(y,\cdot)\|_T\le \exp(A^2-Ay+o(N))
$$
uniformly for $1\le j\le k$; here $k(A+1)\log T=O(k^3\sqrt N)=o(N)$ and $A^2=o(N)$.

Every outer factor has $d\le U^j\le e^{(1-\eta)N}$, so $y\ge\eta N$, and $Ay\ge4N$. Furthermore the usual local exponent bound strictly below $1/2$ gives $C_m=\sum_n|m(n)|n^{-3/2}<\infty$, and
$$
\sum_{d\le U^j}|M_U^{*j}(d)|d^{-1/2}\le C_m^j e^{(1-\eta)N}.
$$
The entire Type-I sum has weighted norm at most $e^{-3N+o(N)}$, including the binomial coefficients. This is an *unconditional* estimate; it does not involve any estimates of $L'/L$ in the critical strip.

To reinsert $W_N$, note that $\sum |c(n)|n^{-3/2}$ and $\sum|b_U(n)|n^{-3/2}$ are bounded independently of $U$. The latter follows from $b_U=\delta-a*M_U$ and absolute convergence. Thus $\sum |R_N(n)|n^{-3/2}\le C_\pi^{k+1}$. Uniformly over the samples, for $n\notin W_N$,
$$
nK(x-\log n)\le e^{-5N/4+O(\sqrt N)}.
$$
The discarded weighted norms of the full witnesses of $c$ and $R_N$ are at most this bound times $C_\pi^{k+1}$ and $\|1\|_T=e^{o(N)}$. This proves (B2). Taking the Euclidean norm over the $J_N+1$ samples and applying the triangle inequality preserves the rate in equation (14) of the extension. $\square$

This analytic step does not apply without modification to a pole-bearing finite L-function, since shifting $F_j$ then crosses poles.

## 4. Refine each retained coefficient into its factor witnesses

For each surviving product introduce the ordered tuple
$$
\mathbf t=(q,v_1,\ldots,v_k),\qquad
q\text{ a prime power},\quad v_i>U,\quad
n(\mathbf t)=q\prod_i v_i\in W_N.
$$
The weight and phase lift at $x,\tau$ are
$$
w_{\mathbf t}(x)=\frac{c(q)\prod_i b_U(v_i)}{\sqrt{n(\mathbf t)}}K(x-\log n(\mathbf t)),
\qquad
w_{\mathbf t}(x)e^{-i\tau\log n(\mathbf t)}.
$$
Multiplicative coarsening is the exact pushforward $\mathbf t\mapsto n(\mathbf t)$, yielding $S_{R_N}$. Associativity of convolution makes successive coarsenings path independent. This realizes the refinement and phase-lift operations from the Witness and Bridge Functor constructions in this specific arithmetic model; it is not a claim that the abstract functors alone establish analytic cancellation.

The support budget now forces *every coordinate* to be subexponential:
$$
\log q\le \eta N+3\sqrt N,\qquad
\log v_i\le (1/k+1/k^2-1/k^3)N+3\sqrt N.
$$
Let $M_N$ be the exponential of $(1/k+1/k^2)N+3\sqrt N$, rounded up. All coordinates are bounded by $M_N$, while the total product is of size $e^N$.

## 5. Independent diagonal and multiplicity bounds

For each $\epsilon>0$,
$$
\sum_n |a(n)|^2n^{-1-\epsilon}<\infty,\quad
\sum_n |m(n)|^2n^{-1-\epsilon}<\infty,\quad
\sum_n |c(n)|^2n^{-1-\epsilon}<\infty. \tag{B3}
$$
At an unramified prime the Cauchy identity expands the Rankin--Selberg local series as $\sum_\lambda|s_\lambda(\alpha_p)|^2t^{|\lambda|}$. The complete and elementary symmetric polynomials $a(p^h)$ and $(-1)^hm(p^h)$ are respectively the one-row and one-column Schur polynomials. Their squares are bounded by the corresponding nonnegative Rankin--Selberg coefficients. For $c(p^h)$ the Rankin--Selberg logarithmic derivative gives the square of the Satake power sum, with the additional logarithmic factor absorbed by a sacrifice in $\epsilon$. The finitely many ramified primes are handled by the fixed local exponent bound below $1/2$.

Divisor Cauchy--Schwarz and $d(n)\ll_\epsilon n^{\epsilon/2}$ now give
$$
\sup_{U>1}\sum_n |b_U(n)|^2n^{-1-\epsilon}\le C_{\pi,\epsilon}.
$$
For example use $b_U=a*(m-M_U)$ and apply the divisor inequality before summing, with the exponent $1+\epsilon/2$ on each convolution factor.

It follows that uniformly in $x$,
$$
D_N(x)=\sum_{\mathbf t}|w_{\mathbf t}(x)|^2
\le \|K\|_\infty^2 e^{\epsilon(N+3\sqrt N)}C_{\pi,\epsilon}^{k+1}=e^{o(N)}
\quad\text{as an upper bound}. \tag{B4}
$$
Take a limsup divided by $N$ for each fixed $\epsilon$, then let $\epsilon\downarrow0$. No uniformity of $C_{\pi,\epsilon}$ as $\epsilon\downarrow0$ is needed.

The number of ordered tuples in each fiber of $n(\mathbf t)$ is at most $d_{k+1}(n)$, and
$$
\sup_{n\in W_N}d_{k+1}(n)=e^{o(N)}. \tag{B5}
$$
To see the required uniformity for growing $k$, write $d_{k+1}(n)=\prod_{p^h\parallel n}\binom{h+k}{k}$. Primes $p\le\sqrt N$ contribute at most $O(\sqrt N k\log(N+k))$ to its logarithm. For larger primes, $\sum h=O(N/\log N)$ and $\binom{h+k}{k}\le(k+1)^h$ by counting assignments of $h$ distinguishable factors. The logarithm of their contribution is $O(N\log(k+1)/\log N)$. Both are $o(N)$.

Product-fiber Cauchy--Schwarz thus costs only $e^{o(N)}$. The total tuple count is at most $e^{N+o(N)}$ and $(\sum_{\mathbf t}|w_{\mathbf t}|)^2\le e^{N+o(N)}$.

## 6. A new rigorous hierarchy of arithmetic interactions

Expanding the twist norm over refined witnesses produces the exact energy kernel
$$
\sqrt{2\pi}T\sum_{\mathbf t,\mathbf t'}
 w_{\mathbf t}(x)\overline{w_{\mathbf t'}(x)}
 \exp\left(-\frac{T^2}{2}\log^2\frac{n(\mathbf t)}{n(\mathbf t')}\right). \tag{B6}
$$
Set $\Delta=2\sqrt N/T$. The part with logarithmic product separation at least $\Delta$ is absolutely $e^{-N+o(N)}$ even after summation over samples. All pairs in the same product fiber have absolute contribution at most $e^{o(N)}$ by (B4)--(B5) and the inequality $2|zw|\le |z|^2+|w|^2$.

Let $d_H$ be Hamming distance on the ordered tuples.

**Theorem 3 (low-order arithmetic correlation bound).** For *any* integer sequence $r_N=o(k)$, the absolute contribution of all pairs satisfying $d_H(\mathbf t,\mathbf t')\le r_N$ to (B6), summed over samples, is at most $e^{o(N)}$.

**Proof.** Each tuple has at most
$$
\sum_{h=0}^{r_N}\binom{k+1}{h}M_N^h\le 2^{k+1}M_N^{r_N}=e^{o(N)}
$$
such neighbors. The symmetric relation has this maximum row degree. Apply $2|w_{\mathbf t}w_{\mathbf t'}|\le |w_{\mathbf t}|^2+|w_{\mathbf t'}|^2$ and (B4); the kernel is bounded by one prior to its prefactor. Both the prefactor $\sqrt{2\pi}T$ and sample count are $e^{o(N)}$. $\square$

The same bound holds if the defect slots are matched up to permutation before counting disagreements: the neighbor degree increases by at most $k!=e^{o(N)}$. The distinguished prime-power slot can be kept fixed in that matching. More quantitatively, allowing $r_N=\lfloor\rho k\rfloor$ for fixed $0<\rho\le1$ yields an upper bound $e^{\rho N+o(N)}$ rather than a subexponential bound.

Take $r_N=\lfloor\sqrt{k}\rfloor$. Define $\mathscr H_N$ as the pairs satisfying all three:
- distinct products;
- $0<|\log(n(\mathbf t)/n(\mathbf t'))|<\Delta$;
- $d_H(\mathbf t,\mathbf t')>r_N$.

The exact remaining aggregate is
$$
H_N=\sqrt{2\pi}T\sum_{l=0}^{J_N}\Re
\sum_{(\mathbf t,\mathbf t')\in\mathscr H_N}
w_{\mathbf t}(x_l)\overline{w_{\mathbf t'}(x_l)}
e^{-T^2\log^2(n(\mathbf t)/n(\mathbf t'))/2}. \tag{B7}
$$
By (B2), the energy-rate identity in the extension, and the disjoint partition of pairs into same-product, remote, low-order distinct near pairs, and $\mathscr H_N$,
$$
\boxed{d_\pi=\lim_{N\to\infty}\frac{\log(1+[H_N]_+)}{2N}.} \tag{B8}
$$
Indeed the energy is nonnegative and differs from $H_N$ by terms bounded in absolute value by $e^{o(N)}$, together with the exponentially small witness error in norm. This preserves the logarithmic rate, including when the rate is zero.

**The only remaining target in this reduction is $[H_N]_+\le e^{o(N)}$.** It is a collective correlation of actual inverse Euler-product defects across a growing number of independently varying factor slots. No assumption of independent phases has been made. Equation (B8) is an equivalence, not a solution.

## 7. A second refinement: isolate the inverse coefficients themselves

There is a stronger support observation. Expand each inverse defect using its actual arithmetic definition:
$$
b_U(v)=\sum_{de=v,\ d>U}m(d)a(e).
$$
The $k$ large inverse factors already expend at least $(1-\eta)N$ of the logarithmic product budget. Consequently all the ordinary Euler coefficients and the prime-power source together have product
$$
h=q\prod_{i=1}^k e_i \le H=\exp(\eta N+3\sqrt N)=e^{o(N)}.
$$
This is an exact constraint, not a hypothesis about typical factors. Write $m_{>U}=m-M_U$, $A_k=c*a^{*k}$, and $P_{k,U}=m_{>U}^{*k}$. Then
$$
R_N=A_k*P_{k,U}.
$$
In the retained witness this gives the exact further bridge
$$
S_{R_N}(x,\tau)=
\sum_{h\le H}\frac{A_k(h)}{h^{1/2+i\tau}}
\sum_{D:\ hD\in W_N}
\frac{P_{k,U}(D)}{D^{1/2+i\tau}}K(x-\log h-\log D). \tag{B9}
$$
The total normalized absolute outer coefficient is subexponential:
$$
\sum_{h\le H}\frac{|A_k(h)|}{\sqrt h}
\le H\left(\sum_n |c(n)|n^{-3/2}\right)
\left(\sum_n |a(n)|n^{-3/2}\right)^k=e^{o(N)}. \tag{B10}
$$
By Minkowski in the weighted twist space, jointly over all samples, it follows that a **sufficient independent arithmetic target** is
$$
\sup_{1\le h\le H}\sum_{l=0}^{J_N}
\int_{\mathbb R}e^{-\tau^2/(2T^2)}
\left|\sum_{D:\ hD\in W_N}
\frac{P_{k,U}(D)}{D^{1/2+i\tau}}
 K(x_l-\log h-\log D)\right|^2d\tau
\le e^{o(N)}. \tag{B11}
$$
Unlike (B8), (B11) is only asserted to be sufficient, not equivalent. If an off-line zero produces positive exponential energy growth, (B9)--(B10) force at least one such inverse-only family to carry that growth rate or larger.

This eliminates the $a$-coefficients and prime-power source from the remaining *large-coordinate* correlation problem. All the hard phases can now be sought in the product of inverse coefficients $m(d_i)$ with $d_i>U$. In the GL(1) Dirichlet case these are exactly $\mu(d_i)\chi(d_i)$, with squarefree support; in general they are the multiplicative inverse local symmetric-polynomial coefficients. The cancellation demanded by (B11) is not implied by squarefree support or local Rankin--Selberg norms. Its narrow multiplicative bands still involve many jointly varying large factors.

For a Dirichlet character there is an especially revealing exact identity:
$$
P_{k,U}(D)=\chi(D)(-1)^{\Omega(D)}B_{k,U}(D),\qquad
B_{k,U}(D)=\#\{(d_1,\ldots,d_k):d_i>U,\ \mu(d_i)^2=1,\ \prod_i d_i=D\}. \tag{B12}
$$
Each squarefree factor contributes $\mu(d_i)=(-1)^{\Omega(d_i)}$, and $\Omega$ is additive under multiplication even when factors share primes. Thus **every decomposition of the same product has the same phase**. The inverse bridge cannot generate phase cancellation by splitting a product into additional histories in this GL(1) model. Its residual cancellation must be across distinct products; (B11) becomes a weighted Liouville/character correlation with the exact nonnegative balanced-factor multiplicity $B_{k,U}$. This is a concrete diagnostic for any proposed higher-order bridge contraction: it must use arithmetic cancellation between products, not phases that disappear under coarsening.


## 8. Why further abstract refinement is insufficient

There is a useful stress test. Set $P=e^{N/k}$. By the prime number theorem there are $e^{N/k-o(N/k)}$ primes in $[P,2P]$. Partition the logarithmic interval into $O(kT)$ bins of width at most $1/(kT)$; since $\sqrt N=o(N/k)$, some bin still contains $e^{N/k-o(N/k)}$ primes. Split that bin into $k$ disjoint sets of equal size $B=e^{N/k-o(N/k)}$. Take one prime from each set and fix $q=2$.

All these tuples have distinct products by unique factorization, lie in $W_N$ for large $N$, have the proper coordinate bounds, and all log-products are within $1/T$ of one another. With artificial coherent weights $B^{-k/2}$ their diagonal sum is one, but the Gaussian pair sum is at least $e^{-1/2}B^k=e^{N-o(N)}$; the low-order part is subexponential by the row-degree argument. This example is **not** an automorphic coefficient sequence, or a counterexample to GRH. It demonstrates that even unique factorization, narrow cells, product-fiber multiplicity control, path-independent coarsening, and low-order absolute bounds cannot force collective phase contraction.

The next independent arithmetic estimate must exploit the signed definition
$$
b_U(v)=\sum_{d\mid v,\ d>U}m(d)a(v/d),
$$
or another property of actual Euler coefficients, not just the support and norm of an abstract bridge. For example, one can study conditional signed correlations of these divisor sums in narrow multiplicative bands after conditioning on the other slots. A bound for each fixed-order correlation is not enough, because the number of varying slots grows and coherent products can survive all such bounds.

## 9. Relation to the Witness and Bridge Functors

- **Distinction:** each divisor-level factor history is preserved as a refined witness, not replaced by its product until the coarsening map.
- **Multiplicity:** the loss of information in the product map has a subexponential fiber bound (B5).
- **Bridge:** the inverse transport is provided concretely by $a*m=\delta$; truncation gives the exact defect $b_U$, and repeated composition gives (B1).
- **Phase and composition:** phases on the logarithmic coordinate multiply exactly under factor composition. This is an arithmetic realization of the phase-lifted, path-independent bridge, not a postulated random phase.
- **Independent arithmetic rigidity:** holomorphic elimination, the Rankin--Selberg diagonal, and the subexponential low-order bound are all independent of GRH.
- **Open hinge:** collective contraction of actual defects in (B7), beyond every $o(k)$-order estimate. An abstract isometry or norm-preserving transport cannot be substituted for it.

## 10. Verification scope and sources

The accompanying finite tests check the convolution identity, support cutoff, phase-preserving pushforward, exact pair partition, fiber and Hamming bounds, and a coherent stress example. They do not prove the analytic asymptotic estimates, verify GRH, or constitute Lean formalization. The theorem proofs above supply the asymptotic arguments.

- Akbar Akbari Esfahani, [Witness Functors](../paper_witness/main.tex) and [Bridge Functor](../paper_spectral/Bridge.lean).
- [Paper III automorphic extension](RESEARCH_DRAFT.md), especially the norm-twist energy identity and localized near-diagonal target.
- [Vaughan's identity](https://encyclopediaofmath.org/wiki/Vaughan_identity), for the classical algebraic decomposition context.
- Standard Cauchy identity for Schur polynomials and absolute convergence of the Rankin--Selberg L-function to the right of 1; the automorphic analytic inputs are those of the extension. The functional-equation bound here is applied to entire $L$ and $L'$, not to $L'/L$.
