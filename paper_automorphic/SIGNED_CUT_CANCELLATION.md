# Signed cut cancellation: an unconditional small-prime theorem

December 26, 2026. Supplement to [Fourth-order mixed loops](FOURTH_ORDER_MIXED_LOOPS.md) and [the near-diagonal inverse bridge](NEAR_DIAGONAL_BRIDGE.md).

**Status:** a genuine square-root-scale cancellation theorem, uniform over all jointly observed small-prime cuts, plus a precise remaining interaction, a necessary transport-scale constraint, and an independently derived inverse recurrence. The actual large-prime parity cancellation remains open. This calculation treats fixed nonprincipal Dirichlet characters (GL(1)); it is not a proof of GRH or a higher-rank cancellation theorem.

## 1. The cut-discrepancy objective

Let $\chi$ be a fixed nonprincipal primitive Dirichlet character modulo $q$. Write
$$
m(n)=\mu(n)\chi(n)=\mu(n)^2\lambda(n)\chi(n),
\qquad \lambda(n)=(-1)^{\Omega(n)}.
$$
In the inverse-bridge scale $X=N/k$, $k=\lfloor\log N\rfloor$, we used
$$
U=e^{(1-k^{-2})X},\qquad
V=e^{(1/k+1/k^2)N+3\sqrt N}.
$$
Thus $\log U=X-o(X)$, $\log V=X+o(X)$ and $B=\log(V/U)=o(X)$.

The sufficient certificate (C14) of the previous supplement is
$$
F(y)=\sum_{U<n\le e^y}\frac{\mu(n)\chi(n)}{\sqrt n},
\qquad
|F(\log V)|+\int_{\log U}^{\log V}|F(y)|dy\le e^{o(X)}.
\tag{D1}
$$
We will now derive cancellation for an actual, substantial class of recursive divisor observations rather than assume cancellation of the phases.

## 2. Independently cancel every bounded function of the small-prime cuts

A finite prime set $\mathcal P$ defines the family of bipartitions
$$
\kappa_p(n)=1_{p\mid n},\quad p\in\mathcal P,qquad
R_{\mathcal P}(n)=\{p\in\mathcal P:p\mid n\}.
$$
Their joint witness retains the complete pattern. Any bounded function of that pattern may include arbitrarily high-order interactions. No independence between the cuts is assumed.

Define
$$
E(\mathcal P)=\prod_{p\in\mathcal P}
\left(1+\frac{2}{\sqrt p}+\frac{2}{p}\right).
$$

**Theorem 1 (uniform conditioned squarefree-character cancellation).**
For every complex function $G$ on the joint divisor patterns with $|G|\le1$, and all $x\ge1$,
$$
\boxed{
\left|\sum_{n\le x}\mu(n)^2\chi(n)G(R_{\mathcal P}(n))\right|
\le q\sqrt x\,E(\mathcal P).
} \tag{D2}
$$
The bound is uniform in $G$, including functions chosen adversarially after the set of patterns is known.

**Proof.** First fix a squarefree divisor $d$. The sum over its divisibility cut is
$$
C_d(x)=\sum_{\substack{n\le x\\d\mid n}}\mu(n)^2\chi(n)
=\chi(d)\sum_{\substack{m\le x/d\\(m,d)=1}}\mu(m)^2\chi(m).
$$
If $\chi(d)=0$ the sum vanishes. Otherwise insert the exact squarefree inclusion-exclusion identity $\mu(m)^2=\sum_{a^2\mid m}\mu(a)$, and enforce $(m,d)=1$. Writing $m=a^2\ell$ gives
$$
C_d(x)=\chi(d)\sum_{\substack{a\le\sqrt{x/d}\\(a,d)=1}}
\mu(a)\chi(a)^2
\sum_{\substack{\ell\le x/(da^2)\\(\ell,d)=1}}\chi(\ell).
$$
Expand the remaining coprimality condition by summing $e\mid d$, and write $\ell=ej$. Since $\chi$ is nonprincipal, complete periods sum to zero and every prefix character sum has modulus at most $q$. Only $a^2e\le x/d$ contribute. Therefore
$$
|C_d(x)|\le q\sqrt{x/d}\sum_{e\mid d}e^{-1/2}
=q\sqrt{x/d}\prod_{p\mid d}(1+p^{-1/2}).
\tag{D3}
$$
This cancellation arises from the actual periodic character phase, not from a random phase model.

Next any function of the Boolean refinement lattice has the exact incidence-inversion representation
$$
G(R_{\mathcal P}(n))
=\sum_{D\subseteq R_{\mathcal P}(n)}g(D),\qquad
g(D)=\sum_{J\subseteq D}(-1)^{|D\setminus J|}G(J).
$$
Since $|G|\le1$, $|g(D)|\le2^{|D|}$. Let $d_D=\prod_{p\in D}p$. Combine the exact representation with (D3):
$$
\begin{aligned}
\left|\sum_{n\le x}\mu(n)^2\chi(n)G(R_{\mathcal P}(n))\right|
&\le\sum_{D\subseteq\mathcal P}2^{|D|}|C_{d_D}(x)|\\
&\le q\sqrt x\prod_{p\in\mathcal P}
\left(1+2p^{-1/2}(1+p^{-1/2})\right).
\end{aligned}
$$
All cut interactions have been retained by the incidence inversion. This proves (D2). $\square$

For $\mathcal P=\{p\le z\}$, the elementary Chebyshev upper bound for the prime-counting function (or the prime number theorem) and partial summation give
$$
\log E(\mathcal P)\le
2\sum_{p\le z}p^{-1/2}+2\sum_{p\le z}p^{-1}
=O(\sqrt z/\log z).
$$
We may take $z=X^2$ (or $X^2(\log X)^{2-\epsilon}$ with fixed $\epsilon>0$), and the entire refinement cost is $e^{o(X)}$.

Partial summation in (D2) gives uniformly for $U<Y\le V$,
$$
\boxed{
\left|\sum_{U<n\le Y}\frac{\mu(n)^2\chi(n)}{\sqrt n}
G(R_{\mathcal P}(n))\right|
\le q E(\mathcal P)(2+\tfrac12\log(Y/U))
=e^{o(X)}.
} \tag{D4}
$$
This includes parity of *all* the observed small primes, all mixed Boolean interactions among them, and arbitrary coarsenings of the joint observation. It is a square-root-scale result for a genuinely signed arithmetic measure.

**Corollary (total variation over all cut cells).** For each pattern $P$ define
$$
C_P(y)=\sum_{\substack{U<n\le e^y\\R_{\mathcal P}(n)=P}}
\frac{\mu(n)^2\chi(n)}{\sqrt n}.
$$
In (D4) choose $G(P)$ to be the conjugate phase of $C_P(y)$ (arbitrary at zero). Then
$$
\boxed{\sup_{\log U\le y\le\log V}
\sum_P|C_P(y)|\le e^{o(X)}.} \tag{D5}
$$
No number-of-cells factor is lost. This is stronger than controlling finitely many predetermined correlations. It independently establishes character-phase cancellation on the complete small-prime observation.

## 3. Expose the unresolved mixed-cut determinant

The actual inverse phase is $\lambda(n)\chi(n)$, not $\chi(n)$ alone. Let
$$
s(P)=(-1)^{|P|},\qquad
\ell(n)=(-1)^{\#\{p>z:p\mid n\}}.
$$
On the squarefree support, $\lambda(n)=s(R_{\mathcal P}(n))\ell(n)$.

Now suppose $\chi$ is real and nonprincipal, and omit its zero values (numbers not coprime to the conductor). Within each fixed small-prime pattern $P$ and cut $y$, form the two further bipartitions, by large-prime parity $\ell$ and character sign $\chi$. Let $A_P(y)$ be the $2\times2$ table of **nonnegative** normalized masses
$$
[A_P]_{\sigma,\tau}=\sum_{\substack{U<n\le e^y\\
\mu(n)^2=1,\ R_{\mathcal P}(n)=P\\
\ell(n)=\sigma,\ \chi(n)=\tau}}n^{-1/2},
\quad\sigma,\tau\in\{+1,-1\}.
$$
Write its total, row contrast, column contrast and mixed contrast as
$$
W_P=\sum_{\sigma,\tau}[A_P]_{\sigma,\tau},\quad
L_P=\sum_{\sigma,\tau}\sigma[A_P]_{\sigma,\tau},\quad
C_P=\sum_{\sigma,\tau}\tau[A_P]_{\sigma,\tau},\quad
Q_P=\sum_{\sigma,\tau}\sigma\tau[A_P]_{\sigma,\tau}.
$$
The column contrast $C_P$ is exactly the controlled quantity in (D5).

Direct expansion of the four cells yields the exact mixed relationship
$$
W_PQ_P-L_PC_P=4\det A_P. \tag{D6}
$$
Since $|L_P|\le W_P$, (D5) proves
$$
\boxed{
F(y)=4\sum_{P:W_P>0}s(P)\frac{\det A_P(y)}{W_P(y)}
+O(e^{o(X)})
} \tag{D7}
$$
uniformly in $y$ (empty cells contribute zero). No estimate is assumed for either parity contrast or determinant.

We have consequently eliminated all correlations of the character with the joint small-prime witness, including marginal contributions to the actual inverse discrepancy. The only remaining term in (D7) is the conditional **interaction** between large-prime parity and character sign. This is the precise extra information revealed by the two additional bipartitions after the small-prime observation. Balanced marginals do not force the four-cell determinant to vanish.

For example, the two nonzero cells $A_{++}=A_{--}=W/2$ have exactly zero row and column contrasts, but mixed contrast $W$. This is a logical counterexample to concluding contraction from the margins, not an assertion about the actual arithmetic table.

A sufficient next target is the signed determinant aggregate
$$
G_\star(y)=4\sum_{P:W_P>0}s(P)\det A_P(y)/W_P,
\qquad
|G_\star(\log V)|+\int_{\log U}^{\log V}|G_\star(y)|dy\le e^{o(X)}.
\tag{D8}
$$
By (D7) and $\log(1+B)=o(X)$, (D8) is equivalent at the subexponential scale to (D1) in this real-character model. It has not been proved. For complex characters a centered interaction with the character phase replaces the binary-sign determinant; the unconditional result (D2)--(D5) holds as stated.

## 4. Why further small-divisor switches cannot finish the transport

The mass carried by small-prime products alone is already subexponential:
$$
\sum_{\substack{a\ \mathrm{squarefree}\\p\mid a\Rightarrow p\le z}}a^{-1/2}
=\prod_{p\le z}(1+p^{-1/2})=e^{o(X)}.
$$
More generally the absolute normalized mass of squarefree numbers whose large-prime part is at most $e^{\rho X}$ is at most $e^{\rho X/2+o(X)}$, for fixed $0\le\rho<1$, by summing $b^{-1/2}$ over large parts $b\le e^{\rho X}$. The total normalized squarefree mass coprime to $q$ in $(U,V]$ is $e^{X/2+o(X)}$: the upper bound follows by summing $n^{-1/2}$ and the lower bound already follows from primes in $[e^X,2e^X]$. Thus the difficult absolute mass is not concentrated on numbers with small large-prime parts.

There is also a necessary scale constraint on the opposite-sign transport certificate (C12)--(C13) for real $\chi$. Suppose a transport has unmatched mass $E_0=e^{o(X)}$ as an upper bound and total logarithmic distance cost $E_1=e^{o(X)}$ as an upper bound. (The previous certificate requires the stronger $E_1\le S^{-1}e^{o(X)}$, which has the same exponential scale.) A matched pair $i\ne j$ has reduced parts $r=i/(i,j)$ and $s=j/(i,j)$, and
$$
|\log(i/j)|=|\log(r/s)|\ge\frac1{\max(r,s)}.
$$
If the reduced parts are bounded by $e^{(1/2-\epsilon)X}$ for some fixed $\epsilon>0$, the distance per unit transported mass is at least $e^{-(1/2-\epsilon)X}$. It follows that the total matched mass carried by **all** such edges is at most
$$
E_1e^{(1/2-\epsilon)X}=e^{(1/2-\epsilon)X+o(X)}.
\tag{D9}
$$
The total matched mass is $e^{X/2+o(X)}$, since the unmatched mass is subexponential and each matched unit uses two units of absolute mass. Hence any successful transport must carry nearly all mass on edges with large reduced arithmetic parts. In particular, a transport using only arithmetically local switches of subexponential-size divisors cannot meet the cost target. This is a restriction on direct opposite-sign transport with additive distance cost; it does not rule out a different signed analytic argument.

## 5. An exact Euler-inverse recurrence with square-root forcing

One can try to derive the remaining cancellation directly from the inverse Euler identity instead of using a sign model.

Define $M(x)=\sum_{n\le x}\mu(n)\chi(n)$, $C(x)=\sum_{n\le x}\chi(n)$, and $r=\lfloor\sqrt x\rfloor$. Since $m*\chi=\delta$, the exact Dirichlet hyperbola partition gives
$$
1=\sum_{d\le r}m(d)C(x/d)
+\sum_{n\le r}\chi(n)M(x/n)-M(r)C(r)
\qquad(x\ge1).
$$
Each product $dn\le x$ lies in at least one of the two half-regions; their overlap is exactly the square $d,n\le r$. Since $|C|\le q$ and $|m|\le1$,
$$
\boxed{
M(x)+\sum_{2\le n\le\sqrt x}\chi(n)M(x/n)
=R(x),\qquad |R(x)|\le 1+2q\sqrt x .
} \tag{D10}
$$
The forcing is already at the square-root scale. Normalize $Z(x)=M(x)/\sqrt x$:
$$
Z(x)+\sum_{2\le n\le\sqrt x}\frac{\chi(n)}{\sqrt n}Z(x/n)
=O_q(1). \tag{D11}
$$
This is a concrete recursive arithmetic bridge between different multiplicative scales. Establishing a subpower bound on $Z(x)$ from the actual forcing would be sufficient for (D1) by partial summation.

There is an exact obstruction to treating the bounded forcing alone as a contraction hypothesis. If an off-line zero $\rho$ of $L(s,\chi)$ with $1/2<\beta=\Re\rho\le1$ existed, then the growing mode $Z_\rho(x)=x^{\rho-1/2}$ would satisfy the same **bounded-forcing class**:
$$
Z_\rho(x)+\sum_{2\le n\le\sqrt x}\frac{\chi(n)}{\sqrt n}Z_\rho(x/n)
=x^{\rho-1/2}\sum_{n\le\sqrt x}\chi(n)n^{-\rho}
=O_{\rho,q}(x^{(\beta-1)/2}).
\tag{D12}
$$
The last step follows from $L(\rho,\chi)=0$ and summation by parts on the tail of the conditionally convergent character series in $\Re s>0$ using $|C|\le q$. This is a conditional test of the proposed proof method, not the assertion of an off-line zero. It shows exactly why a proof of uniform stability for every bounded forcing would itself carry the zero-location problem. The special arithmetic dependence of $R$ on the small-scale coefficients, not just its magnitude, must enter any attempt to close (D11).

## 6. Independent analytic check on the strength of the target

The integrated cut discrepancy alone has a direct zero-free implication, independent of the prior growing-order reduction. In particular, it cannot be treated as a routine decorrelation lemma.

**Theorem 2.** If for some $\alpha\ge0$ the actual $F_N$ in (D1) satisfies
$$
\int_{\log U_N}^{\log V_N}|F_N(y)|dy\le e^{\alpha X+o(X)}
$$
for all sufficiently large integers $N$, then $L(s,\chi)$ has no zeros in $\Re s>1/2+\alpha$.

**Proof.** For every sufficiently large integer $j$, choose $k$ with $k=\lfloor\log(jk)\rfloor$ and put $N=jk$, so $X=j$. Such $k$ exists: $\lfloor\log(jk)\rfloor-k$ starts positive and eventually turns negative and decreases by at most one at each step. Also $k\asymp\log j$. Hence the window $[\log U_N,\log V_N]$ contains $[j-1,j+1]$ for large $j$.

Use a smooth partition of unity in logarithmic position with $\phi_j(y)=\phi(y-j)$ supported on $[j-1,j+1]$ and uniformly bounded derivatives. For $s$ in a compact subset of $\Re s>1/2+\alpha$, form
$$
H_j(s)=\sum_n\frac{m(n)}{\sqrt n}\phi_j(\log n)e^{-(s-1/2)\log n}.
$$
Stieltjes integration by parts inside that window has no endpoint terms, since the test function vanishes there. Writing $\sigma=\Re s$ gives
$$
|H_j(s)|\le C e^{-(\sigma-1/2)j}\int_{\log U_N}^{\log V_N}|F_N(y)|dy
\le C e^{-(\sigma-1/2-\alpha)j+o(j)}.
$$
Here the constant is uniform on each compact set. The sum of the $H_j$ therefore converges normally to a holomorphic function there, after adding a finite initial contribution. In the absolutely convergent right half-plane it equals $\sum m(n)n^{-s}=1/L(s,\chi)$ by the partition of unity. The identity theorem extends $L(s,\chi)\sum_j H_j(s)=1$ to the indicated half-plane. Thus no zero of $L$ can lie there. $\square$

At $\alpha=0$, this establishes the GRH zero-free half-plane for the fixed character; the usual functional-equation symmetry then gives the critical-line assertion. Thus the desired remaining cancellation carries the full zero-free content, even without the preceding Paper III machinery.

## 7. What has and has not been obtained

- A genuinely unconditional square-root-scale bound for the entire class of small-prime conditioned squarefree-character witnesses, including arbitrary joint interactions and total variation across all cells, (D2)--(D5).
- Exact isolation of the missing term as a large-prime parity/character mixed interaction (D6)--(D8), rather than treating two balanced marginals as independence.
- A quantitative obstruction to finishing with small-divisor opposite-phase matching (D9).
- A recursive inverse equation whose forcing has the required square-root size (D10), with the unresolved stability step identified precisely (D12).
- A direct analytic proof that the actual integrated cut-discrepancy target implies the zero-free strip (Theorem 2).

The next proof attempt must use the actual large-prime parity contribution or the signed, scale-dependent forcing in (D10); neither can be replaced by a marginal or a uniform norm bound. Classical short-interval results by [Matomäki and Radziwiłł](https://annals.math.princeton.edu/2016/183-3/p06) provide substantial Möbius cancellation on almost all short intervals, but the qualitative cancellation conclusion is not the required uniform square-root exponent. No such exponent has been inferred from it here.

The finite regression tests verify the exact inclusion-exclusion bounds, Boolean inversion, all-cell total variation, mixed determinant identity using actual inverse coefficients, transport threshold, hyperbola identity, and the log-window coverage. They are not a proof of the unresolved asymptotic estimate. All proofs above are explicit; no Lean formalization is claimed.
