# Paper III extension: Automorphic spectral rigidity and the arithmetic bridge

Research draft, 25 December 2026. Based on `paper_spectral/Paper-III-v6.tex`
(16 December 2026), `paper_witness/main.tex` (21 November 2026),
`paper_spectral/Witness.lean`, and `paper_spectral/Bridge.lean` in
SPTB-RiemannHypothesis, main tree `00e3b7aba661a5adcddcc4219e66f662409c1540`.

**Status.** The detector and diagonal-energy results below are mathematical
derivations from classical automorphic analytic inputs, not a new proof of GRH.
They have not yet been independently refereed or formalized in Lean. The
off-diagonal arithmetic estimate is an explicit open proof obligation in this
project. No theorem here assumes RH, GRH, or Ramanujan to establish the detector
or diagonal bound. The numerical checks exercise finite identities only.

## 1. Automorphic data and normalization

Fix one irreducible unitary cuspidal automorphic representation $\pi$ of
$\mathrm{GL}_r(\mathbb A_{\mathbb Q})$. Write $\tilde\pi$ for its contragredient,
$Q_\pi$ for its conductor and

$$
\mathcal L_\pi(s)=Q_\pi^{s/2}\prod_{j=1}^r\Gamma_{\mathbb R}(s+\mu_{\pi,j})L(s,\pi),
\qquad \Gamma_{\mathbb R}(s)=\pi^{-s/2}\Gamma(s/2).
$$

The symbol $\pi$ in the gamma normalization is the numerical constant. The
completed function satisfies $\mathcal L_\pi(s)=\epsilon_\pi\mathcal L_{\tilde\pi}(1-s)$
and $\mathcal L_{\tilde\pi}(s)=\overline{\mathcal L_\pi(\bar s)}$.
Consequently its zeros are reflected by $\rho\mapsto1-\bar\rho$ within the same
representation; conjugation alone need not preserve them. All zeros below are
zeros of the **completed** function, counted with analytic multiplicity. Its only
possible poles in this cuspidal class are those of $\zeta(s+i\tau)$ for a unitary
idele-norm character, namely $1-i\tau$ and $-i\tau$ (both simple).

At each finite place let $\alpha_{\pi,j}(p)$ be the parameters of the standard
local factor, padded by zero where its degree is less than $r$. Then

$$
c_\pi(p^k)=\log p\sum_j\alpha_{\pi,j}(p)^k,\quad c_\pi(n)=0\ (n\ne p^k),
\quad -L'/L(s,\pi)=\sum_{n\ge2}c_\pi(n)n^{-s}.
$$

We use the following classical inputs for fixed $\pi$: the meromorphic continuation
and functional equation; all completed zeros in the open unit strip; the local
count $\sum_{t\le\Im\rho<t+1}m_\pi(\rho)=O_\pi(\log(3+|t|))$; the usual
explicit formula (or the contour proof using good heights avoiding zeros);
and a local parameter bound $|\alpha_{\pi,j}(p)|\le p^\theta$ and
$\Re\mu_{\pi,j}\ge-\theta$ for some $0\le\theta<1/2$ depending at most on degree.
At bad primes we use the standard local bounds and allow constants depending on
the fixed representation; all are included, not silently discarded. The count
follows from the automorphic Riemann–von Mangoldt formula. The subsequent
Rankin–Selberg step uses absolute convergence of the log derivative of
$L(s,\pi\times\tilde\pi)$ on $\Re s>1$ and the unramified trace identity.
See the sources at the end. No uniformity in varying conductor or degree is
claimed here.

## 2. Exact Gaussian arithmetic observation

Keep the kernel and sample schedule of Paper III v6:

$$K(y)=\frac{e^{-y^2/4}}{2\sqrt\pi},\qquad H_x(s)=e^{(s-1/2)^2+(s-1/2)x}.$$

Let $\mathcal P_\pi$ be the multiset of poles of the completed function and let
$W_\pi(x)=\sum_{\omega\in\mathcal P_\pi}H_x(\omega)$ (repeat according to pole order).
Set $A_\pi(s)=\frac12\log Q_\pi+\sum_j\Gamma_{\mathbb R}'/\Gamma_{\mathbb R}(s+\mu_{\pi,j})$ and, on a fixed line $c>2$,

$$G_\pi(x)=\frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty}A_\pi(s)H_x(s)\,ds,
\qquad S_\pi(x)=\sum_{n\ge2}\frac{c_\pi(n)}{\sqrt n}K(x-\log n).$$

**Lemma 1 (completed explicit formula).** For every real $x$,

$$
Z_\pi(x):=\sum_\rho m_\pi(\rho)e^{(\rho-1/2)^2+(\rho-1/2)x}
=W_\pi(x)+G_\pi(x)+G_{\tilde\pi}(-x)-S_\pi(x)-S_{\tilde\pi}(-x). \tag{1}
$$

Proof. Gaussian inversion as in v6 gives $S_\pi(x)-G_\pi(x)$ as the integral of
$-\mathcal L_\pi'/\mathcal L_\pi(s)$ against $H_x$ on the right line. By the
functional equation its integral on the left line $1-c$ is
$-S_{\tilde\pi}(-x)+G_{\tilde\pi}(-x)$: use $H_x(1-s)=H_{-x}(s)$ and reverse the
vertical orientation. The difference of right and left integrals is the sum
of residues, positive at poles of $\mathcal L_\pi$ and negative at zeros. The
Gaussian kills the horizontal sides along good heights; equivalently apply the
classical completed explicit formula with this test function. The local count
gives absolute convergence of the zero sum. Rearrange. No assumption about
self-duality, zero location inside the strip, or sign of a prime coefficient is
used. $\square$

In particular, the archimedean correction is completely arithmetic/analytic
metadata, not recovered from zeros. An alternative absolutely convergent real
integral useful for verification is (with Euler's constant $\gamma_E$):

$$
\begin{aligned}
G_\pi(x)&=\tfrac12(\log Q_\pi-r\log\pi-r\gamma_E)K(x)\\
&\quad+\tfrac12\sum_j\int_0^\infty
\frac{e^{-u}K(x)-e^{-(1/2+\mu_{\pi,j})u/2}K(x-u/2)}{1-e^{-u}}\,du.
\end{aligned} \tag{2}
$$

This follows from $\psi(z)=-\gamma_E+\int_0^\infty(e^{-u}-e^{-zu})/(1-e^{-u})\,du$
for $\Re z>0$, Gaussian inversion and Fubini. The numerator vanishes to first
order at $u=0$; cancellation is kept inside the integral. For $0<u<1$, the
quotient is bounded uniformly in $x$ by the supremum norms of $K$ and $K'$ and a
constant depending on $\mu$. For $u\ge1$, the two terms are bounded by integrable
exponentials times $\|K\|_\infty$, since $\Re(1/2+\mu)>0$. Thus $G_\pi(x)=O_\pi(1)$
on the entire real axis. The dual prime sum $S_{\tilde\pi}(-x)=O_\pi(e^{-x^2/4})$
for $x\ge0$, by the Gaussian inequality $K(-x-\log n)\le e^{-x^2/4}K(\log n)$
and the local coefficient bound.

### Finite arithmetic-only statistic

For an integer $N\ge1$ let

$$\mathcal W_N=\{n\in\mathbb N:|\log n-N|\le3\sqrt N\},\quad
J_N=\lfloor N^{3/4}\rfloor,\quad x_{N,j}=N+j/N^2.$$

Define $M_\pi(x)=0$ if the completed function is entire; otherwise, for
$L(s,\pi)=\zeta(s+i\tau)$, let $M_\pi(x)=H_x(1-i\tau)$ (the right pole; the
left pole is exponentially small for $x\ge0$). Set

$$P_{\pi,N}(x)=M_\pi(x)-\sum_{n\in\mathcal W_N}\frac{c_\pi(n)}{\sqrt n}K(x-\log n),\qquad
B_{\pi,N}=\max_{0\le j\le J_N}|P_{\pi,N}(x_{N,j})|. \tag{3}$$

Only finite prime powers, known gamma/conductor metadata (if using (1) directly),
and known pole data are needed. In (3) archimedean terms may be omitted precisely
because their contribution is bounded. For $N\le x\le N+1$ the omitted prime
tail is $O_\pi(e^{-N})$: in the bin $k\le\log n<k+1$ the local coefficient bound
gives a majorant

$$C_\pi(k+1)e^{(1/2+\theta)k-\max(0,|k-N|-1)^2/4}.$$

At radius $3\sqrt N$ the log of the resulting geometric tail is at most
$(1/2+\theta-9/4)N+O_\pi(\sqrt N+\log N)$, which is less than $-N$ eventually.
Bad primes may be handled by the same bound or separately as finitely many
geometric sequences. The zero tail $|\Im\rho|>2\sqrt N$ is $O_\pi(e^{-N})$ by
the local count and Gaussian factor. Combining these estimates with (1)–(2)
gives a fixed $K_0(\pi)$ such that, uniformly at the samples,

$$\left|P_{\pi,N}(x)-\sum_{|\Im\rho|\le2\sqrt N}m_\pi(\rho)
e^{(\rho-1/2)^2+(\rho-1/2)x}\right|\le K_0(\pi). \tag{4}$$

## 3. Automorphic detector theorem (generalization of v6 A–E)

Define $d_\pi=\sup(\{0\}\cup\{\Re\rho-1/2:\mathcal L_\pi(\rho)=0\})$.

**Theorem 2.** For every fixed $\pi$ as above,

$$\boxed{\lim_{N\to\infty}N^{-1}\log(1+B_{\pi,N})=d_\pi.} \tag{5}$$

The following are equivalent: (i) GRH for $\pi$; (ii) $\sup_N B_{\pi,N}<\infty$;
(iii) $B_{\pi,N}$ has a bounded infinite subsequence; (iv) $\liminf_N\log(1+B_{\pi,N})/N=0$.
In (iv) one may instead ask for $B_{\pi,N}\le e^{\varepsilon N}$ arbitrarily far
out for every $\varepsilon>0$. No conductor-uniform claim follows from this result.

Proof. Apply v6 Section B to distinct exponents $v=\rho-1/2$ with coefficients
$b_v=m_\pi(\rho)e^{v^2}\ne0$ and the finite modes in (4). Their total absolute
coefficient mass is bounded by the local count and Gaussian factor. They number
$O_\pi(\sqrt N\log N)$ and satisfy $8|v|\le N$ eventually. For fixed target $w$
with $\Re w>0$, local finiteness supplies $\delta_w>0$. With $h=N^{-2}$ apply
the product of shifts $\prod_{v\ne w}(S_h-e^{vh})$; every other retained
exponent vanishes and the signal at $w$ gains at least
$(\delta_w/(4N^2))^{q_N}$, where $q_N$ is the number of competitors. Its
observation operator has max-norm at most $3^{q_N}$. Since
$q_N\log N=o(N)$ and $q_N\le J_N$ eventually, the log rate of the samples is
at least $\Re w$ in the liminf, even after the bounded error in (4). Taking
the supremum and using the coefficient mass for the upper bound proves (5).
If $d_\pi=0$, the upper bound is actually constant. Reflection within the same
representation gives GRH from $d_\pi=0$. The convergence of the rate gives all
the remaining equivalences. $\square$

This is a finite witness for the spectral edge, not a proof that the edge is
zero. There are exponentially many integers inside the arithmetic window, and
numerical conditioning from subtracting a pole contribution remains a concern.
The finite-sampling theorem extends to other sample exponents in $(1/2,2]$ as
in v6. A weight-$k$ motivic L-function identified by reciprocity with
$L(s-k/2,\pi)$ is covered by the shift of normalization: its conjectural line
is $(k+1)/2$. Reciprocity itself is not established by the theorem.

## 4. Witness functor: remove the diagonal arithmetic obstruction

Equation (3) is a complex scalar. To retain its phase at every refinement,
assign a leaf to each $n\in\mathcal W_N$. For an entire completed function take
$u_n(x)=c_\pi(n)n^{-1/2}K(x-\log n)$. For a shifted zeta function introduce a
**distributed pole reference**, not one exponentially large compensating leaf:

$$b_n(x)=\int_n^{n+1}t^{-1/2-i\tau}K(x-\log t)\,dt,\qquad
u_n(x)=c_\pi(n)n^{-1/2}K(x-\log n)-b_n(x). \tag{6}$$

Here $c_\pi(1)=0$. The integral over $t\in(0,\infty)$ equals $H_x(1-i\tau)$ by
Gaussian integration with $y=\log t$. Restricting the cells to $\mathcal W_N$
misses only Gaussian tails; the logarithmic boundary can shift by at most
$\log2$, and the same majorant with $\theta=0$ gives $O(e^{-N})$. Thus in both
the entire and pole cases $P_{\pi,N}(x)=-\sum_{n\in\mathcal W_N}u_n(x)+O_\pi(1)$
uniformly at the samples (indeed zero error in the entire case and $O(e^{-N})$
in the pole case).

Let $D_{\pi,N}(x)=\sum_{n\in\mathcal W_N}|u_n(x)|^2$.

**Theorem 3 (independent diagonal bound).** For each fixed $\pi$ and every
$\varepsilon>0$, $D_{\pi,N}(x)=O_{\pi,\varepsilon}(e^{\varepsilon N})$ uniformly
on $N\le x\le N+1$.

Proof. For an unramified prime $p$ and $m=p^k$ let $a_p(k)=\sum_j\alpha_{\pi,j}(p)^k$.
The Rankin–Selberg log derivative has coefficient
$\log p\,|a_p(k)|^2$ at $p^k$. Its absolutely convergent series on $\Re s>1$
therefore gives, for each $\eta>0$,

$$C_{\pi,\eta}=\sum_{p\ \mathrm{unramified},k\ge1}
\frac{\log p\,|a_p(k)|^2}{(p^k)^{1+\eta}}<\infty. \tag{7}$$

For $m\in\mathcal W_N$, $(\log p)^2|a_p(k)|^2/m$ is its summand in (7)
times $\log p\,m^\eta\le(N+3\sqrt N)e^{\eta(N+3\sqrt N)}$.
Since $K$ is uniformly bounded, the unramified diagonal is bounded by this
expression times $C_{\pi,\eta}\|K\|_\infty^2$. Take $\eta<\varepsilon$ and
absorb polynomial and subexponential factors. At each of the finitely many
ramified primes $p$, the series of squared coefficient bounds
$C(\log p)^2\sum_{k\ge1}p^{k(2\theta-1)}$ converges independently of $N$.
Finally Cauchy–Schwarz on the unit-length cells in (6) gives

$$\sum_{n\ge1}|b_n(x)|^2\le\int_1^\infty t^{-1}K(x-\log t)^2\,dt
\le\int_{\mathbb R}K(y)^2\,dy.$$

Combining with $|a-b|^2\le2|a|^2+2|b|^2$ proves the claim. $\square$

This bound is independent of GRH. Rankin–Selberg has removed the local
energy obstruction. The single large pole leaf would have destroyed this
feature; distributing the known pole reference is essential in the pole case.

## 5. The arithmetic bridge: exact interference identity

For any partition $\mathcal P$ of the leaves define a phase-retaining witness
at each cell $C$ by $z_C=\sum_{n\in C}u_n$. The complex vector $(z_C)$ is the
observation; its squared norm is $E(\mathcal P)=\sum_C|z_C|^2$. Coarsening by
merging cells is linear, compositional transport: for every refinement chain
$\mathcal P\to\mathcal Q\to\mathcal R$, the merge maps compose exactly. It is not
an isometry or automatically contractive. This is the explicit bridge model
appropriate to the problem, not an assertion that the earlier abstract bridge
functor alone proves an arithmetic inequality.

For a binary merge $C=A\sqcup B$ the signed bridge interaction is

$$I(A,B)=|z_C|^2-|z_A|^2-|z_B|^2=2\Re(z_A\overline{z_B}). \tag{8}$$

It may be negative. It is invariant under a common global phase, not under
independent changes of phase of the two children. The full phase-retaining
state is needed to compute it; discarding phase is a strict observation loss
in the sense of the Witness Functor. For any binary merge tree from singleton
leaves to the root, (8) telescopes exactly:

$$\left|\sum_n u_n\right|^2=D_{\pi,N}(x)+\sum_{\text{internal nodes }(A,B)}I(A,B)
=D_{\pi,N}(x)+2\Re\sum_{n<m}u_n\bar u_m. \tag{9}$$

Each pair appears once at its least common ancestor. Different trees expose
different decompositions of the same total, retaining path-dependent
interference increments. No independence of prime phases is assumed. A scalar
path cost cannot encode these increments without carrying the complex state.

For the pole-free case first group leaves by their underlying prime $p$ and set
$U_p=\sum_{k:p^k\in\mathcal W_N}u_{p^k}$. There are at most $O(N)$ powers per
prime, so $D^{\mathrm{prime}}=\sum_p|U_p|^2\le O(N)D_{\pi,N}$ is independently
subexponential. In particular all within-prime interference is controlled.
Only **cross-prime phase interaction** remains:

$$C_{\pi,N}(x)=2\Re\sum_{p<q}U_p(x)\overline{U_q(x)}. \tag{10}$$

For poleful cases use integer cells (6); the identical formula uses $n<m$
instead of $p<q$. Write $C^+=\max(C,0)$, and maximize over precisely the sample
cluster in (3).

**Corollary 4 (arithmetic bridge criterion).** For each fixed $\pi$, GRH is
equivalent to

$$\forall\varepsilon>0:\quad\max_j C^+_{\pi,N}(x_{N,j})=O_{\pi,\varepsilon}(e^{\varepsilon N}). \tag{11}$$

It suffices to prove the displayed bound along an unbounded sequence of $N$
for every $\varepsilon>0$ (the sequence may depend on $\varepsilon$). Indeed,
the diagonal is independently subexponential, and (9) plus (5) gives the result
in both directions. No lower bound on $C$ is required, since the full squared
norm is nonnegative. In particular an upper bound for the signed, aggregated
interference is enough; a bound on the sum of absolute pair interactions is
unnecessarily strong. In a bounded-depth balanced tree, an upper bound of
$e^{o(N)}$ on the positive part of each level's *aggregate* interaction would
also suffice, because the number of levels is $O(N)$. This latter condition is
only sufficient; it must not be presented as a consequence of GRH.

### Finite prime-power refinement

The remaining correlation problem is finite in the exponent index for each
fixed degree. For $k\ge K_*$ with $1/K_*<1/2-\theta$, simple counting and the
coefficient bound give the uniform absolute estimate

$$\sum_{p^k\in\mathcal W_N,\ k\ge K_*}|u_{p^k}|\le
\operatorname{poly}(N)\exp\{(1/K_*+\theta-1/2)N+O(\sqrt N)\}$$

in the entire case (for poleful cases apply this to the prime part only).
Indeed $k\le(N+3\sqrt N)/\log 2$ and $p\le\exp((N+3\sqrt N)/K_*)$;
each term is bounded by $\operatorname{poly}(N)\exp((\theta-1/2)(N-3\sqrt N))$.
The resulting tail decays exponentially. Using the classical admissible
$\theta=1/2-1/(r^2+1)$, $K_*=r^2+2$ works. If the representation is known to be
tempered, all powers $k\ge2$ together have subexponential total absolute mass
(the endpoint $k=2$ has exponent zero). Consequently in the tempered, entire
case, the arithmetic target can be reduced to ordinary primes alone. This
is an actual local simplification, not a proof of inter-prime cancellation.

## 6. Necessary new arithmetic input, and a falsification test

The witness functor's finite fiber theorem says that the leaf squared magnitudes
cannot retain the root discrepancy. Take $M=2^L$ leaves, each of magnitude
$1/\sqrt M$. A coherent all-positive phase assignment has diagonal $1$ and root
energy $M$; an alternating sign assignment has the same diagonal and root
energy $0$. Thus the missing witness is phase coherence, not multiplicity or
local sizes alone. These are synthetic phase assignments, not counterexamples
to automorphic GRH. Even Ramanujan bounds on local Satake parameters cannot by
themselves solve the cross-prime correlation problem.

Likewise twist averaging cannot be silently used as a pointwise estimate.
For a prime modulus $q>\max\mathcal W_N$ and any leaf weights, exact character
orthogonality gives

$$\frac1{q-1}\sum_{\chi\bmod q}\left|\sum_n u_n\chi(n)\right|^2=\sum_n|u_n|^2.$$

The target trivial-character channel can still be as large as $(q-1)D$ in
energy. The $q-1$ observation-to-target cost is exponential in $N$, since
$q>\exp(N+3\sqrt N)$ up to rounding. Iterating smaller congruence refinements
and then taking their full joint orthogonality does not remove this cost.
This is a concrete obstruction to a phase-blind or average-only bridge.

The positive target for the next proof attempt is a **phase-covariant
arithmetic bridge** with a subexponential evaluation loss. One precise
way to formulate it, suitable for a trace formula or an amplifier, is:

* Construct a family of arithmetic observations $Y_{\varpi,N}$, a nonnegative
  measure $w_N(\varpi)$ and a zero-free-data amplifier $A_N(\varpi)$ retaining
  the fixed target representation $\pi$ with $A_N(\pi)=1$.
* Prove using arithmetic (not zeros) that
  $\sum_{\varpi}w_N(\varpi)|A_N(\varpi)|^2|Y_{\varpi,N}|^2\le e^{o(N)}$.
  For a continuous family, substitute a valid bounded evaluation functional;
  an individual point has no atom in general.
* Establish $w_N(\pi)^{-1}=e^{o(N)}$ or a comparably bounded evaluation norm,
  and identify $Y_{\pi,N}$ with the centered Gaussian sum up to subexponential
  error. Both the mean-square estimate and evaluation cost must be proved.

If these hold, positivity bounds the individual observation at subexponential
scale, giving (11) and hence GRH for the target. Ordinary character averaging
above demonstrates why an amplifier with only an average bound is insufficient.
For fixed $\pi$, the distinct-prime trace pairing of Hecke eigenvalues is not
orthogonal simply because different Hecke operators commute. A usable trace
formula must quantitatively isolate the target with subexponential loss.

A second candidate is an adelic lattice comparison in the spirit of the
Alpöge–Claude theta-lift method (Banks, §§2, 7–9): identify an actual arithmetic
transport whose log covolume compares local divisibility and archimedean
size with a phase-sensitive insertion detecting (10). A recipe that defines
the lattice volume using the desired bound, or assumes both determinants have
matching main terms without arithmetic proof, is circular. Unlike the special
inert-prime sum used in that proof, general Satake traces are complex; the
construction must account for both independent quadratures or the centered
Hermitian energy. These are proposed research targets; neither has been
established in this draft.

## 7. A target-preserving bridge: imaginary norm twists

There is an important alternative to averaging over genuinely different
representations. For $\tau\in\mathbb R$, let $\pi_\tau$ be the unitary norm
twist with $L(s,\pi_\tau)=L(s+i\tau,\pi)$. Its completed zeros are exactly
$\rho-i\tau$ up to the harmless constant normalization of the completed
function. Hence **every twist has the same spectral edge $d_\pi$**. This permits
averaging without needing to extract a single representation from a family of
different targets. It is a concrete phase transport, not probabilistic
independence of prime coefficients.

For $n\in\mathcal W_N$ put $a_n(x)=c_\pi(n)n^{-1/2}K(x-\log n)$. Define a compactly
supported complex arithmetic measure in the log coordinate by

$$\nu_{N,x}=\sum_{n\in\mathcal W_N}a_n(x)\delta_{\log n}
-\mathbf1_{\mathrm{pole}}\,\mathbf1_{\mathcal I_N}(y)
e^{(1/2-i\tau_0)y}K(x-y)\,dy, \tag{12}$$

where in the pole case $L(s,\pi)=\zeta(s+i\tau_0)$ and
$\mathcal I_N=\bigcup_{n\in\mathcal W_N}[\log n,\log(n+1))$. For any twist,
the Fourier transform $\hat\nu_{N,x}(\tau)=\int e^{-i\tau y}\,d\nu_{N,x}(y)$
equals $-P_{\pi_\tau,N}(x)$ with a uniform $O(e^{-N})$ reference truncation
error (zero error in the entire case). This uses only the modulus-one twist;
the bounds for the tails of the pole-reference integral do not depend on $\tau$.

Let $T_N\ge1$ with $\log T_N=o(N)$, and define the **unnormalized** Gaussian
twist energy

$$\mathcal E_N(T_N)=\sum_{j=0}^{J_N}\int_{\mathbb R}
e^{-\tau^2/(2T_N^2)}|\hat\nu_{N,x_{N,j}}(\tau)|^2\,d\tau. \tag{13}$$

**Theorem 5 (target-preserving averaged detector).** For every such schedule,

$$\boxed{\lim_{N\to\infty}\frac{\log(1+\mathcal E_N(T_N))}{2N}=d_\pi.} \tag{14}$$

Proof of upper bound. For any real $\tau$, the explicit formula for the twist
and the fixed original local count give

$$\left|Z_{\pi_\tau}(x)\right|\le C_\pi e^{d_\pi x}\log(3+|\tau|),$$

since the Gaussian coefficient mass is bounded by a sum over unit bins
centered at $\tau$. The archimedean corrections with parameters
$\mu_{\pi,j}+i\tau$ are bounded by $C_\pi(1+|\tau|)$ uniformly in real $x$:
in (2) only the near-zero numerator derivative acquires a linear $|\tau|$
factor; on $u\ge1$ all absolute bounds are unchanged. The coefficient
magnitudes, dual tail, and pole truncation bounds are uniform under norm
twisting. It follows at the samples that

$$|\hat\nu_{N,x}(\tau)|\le C_\pi e^{d_\pi(N+1)}(1+|\tau|).$$

After Gaussian integration, (13) is at most
$C_\pi(J_N+1)e^{2d_\pi(N+1)}(T_N+T_N^3)$, with the same log rate as
$e^{2d_\pi N}$. The unnormalized choice incurs no loss on a fixed compact
twist interval.

For the lower bound assume $d_\pi>0$ and fix one exponent $w$ with positive
real part. On $|\tau|\le1$ the mode $w-i\tau$ is eventually in the Gaussian
cut, its coefficient has a uniform positive lower bound, and the separations
between modes are invariant under simultaneous imaginary translation. The
mode count, bounded observation error and shift-isolation cost in the proof
of (5) are uniform on this compact interval. Hence
$\max_j|\hat\nu_{N,x_{N,j}}(\tau)|\ge e^{(\Re w-o(1))N}$ uniformly there.
The Gaussian weight is at least $e^{-1/2}$ on $[-1,1]$ and the squared maximum
is bounded by the sum of squared samples. Thus (13) is at least a constant
times $e^{2(\Re w-o(1))N}$. Take the supremum over fixed targets $w$.
Nonnegativity handles $d_\pi=0$. $\square$

In particular, the arithmetic target can now be a positive *integrated*
quadratic form. It suffices to bound (13) subexponentially along an infinite
subsequence for each exponential tolerance; proving separate pointwise
arithmetic bounds for all twists is unnecessary.

### Independent localization to near-diagonal arithmetic interactions

By Gaussian Fourier inversion and Fubini for the finite measure (12),

$$\mathcal E_N(T)=\sqrt{2\pi}T\sum_j\iint
e^{-T^2(y-y')^2/2}\,d\nu_{N,x_{N,j}}(y)\,d\overline{\nu_{N,x_{N,j}}}(y'). \tag{15}$$

This kernel is positive semidefinite as an operator; its individual signed
complex-measure interactions are not necessarily positive. Separate the
measure into the log-cells $[\log n,\log(n+1))$, each containing the atom and its
reference portion (when present). Let $V_n$ denote the total variation in
one cell. The proof of Theorem 3, using $|b_n|$ replaced by the integral of
the reference's absolute value, also gives $\sum_n V_n^2=e^{o(N)}$ uniformly
in the samples. Thus the within-cell part of (15) is independently
subexponential for $T=e^{o(N)}$, since the kernel is at most one and the
number of samples is polynomial. Moreover Cauchy–Schwarz over the finite
cells gives $(\sum_n V_n)^2\le\#\mathcal W_N\sum_n V_n^2=e^{N+o(N)}$.

Choose any subexponentially growing $T_N$ with $T_N/\sqrt N\to\infty$, for
example $T_N=e^{\sqrt N}$, and put $\Delta_N=2\sqrt N/T_N$. The absolutely
valued contribution of all pairs $|y-y'|\ge\Delta_N$ is at most

$$\sqrt{2\pi}T_N(J_N+1)e^{-2N}e^{N+o(N)}=e^{-N+o(N)}. \tag{16}$$

This is an **unconditional suppression of all remote log-pair interference**.
The only term not already bounded independently is the signed aggregate of
distinct-cell interactions with $|y-y'|<\Delta_N$. In the pole-free case this
reduces to a Gaussian-weighted sum over $n\ne m$ with
$|\log(n/m)|<2\sqrt N/T_N$, hence very short multiplicative neighborhoods. The
number of neighboring integers may still be exponential in $N$, so (16) alone
does not solve the problem. It does turn the next arithmetic task into a
specific near-diagonal shifted-correlation estimate:

$$\left[\sqrt{2\pi}T_N\sum_j\Re\iint_{\substack{|y-y'|<\Delta_N\\
\mathrm{cell}(y)\ne\mathrm{cell}(y')}}e^{-T_N^2(y-y')^2/2}\,d\nu(y)\,d\bar\nu(y')\right]_+
\le e^{o(N)}. \tag{17}$$

Here $\nu=\nu_{N,x_{N,j}}$ inside the sum, $[u]_+=\max(u,0)$. By (14)–(16)
this is another sufficient and (at the rate level) necessary arithmetic
criterion. Rankin–Selberg proves the within-cell energy; it does not estimate
(17). One can try arithmetic shifted convolution, bilinear decompositions,
or a phase-covariant lattice comparison on this localized form, without
needing an exponentially costly character-family extraction. No such
near-diagonal estimate is proved here.

## 8. Proof ledger and next steps

| Item | Status |
|---|---|
| Completed Gaussian explicit formula (1) | Derived from standard automorphic explicit formula; independent of GRH |
| Finite-window edge identity (5) | Derived by applying the existing v6 abstract theorem; new automorphic analytic interface needed for Lean |
| Pole reference distribution (6) | Gaussian integral and unit-cell Cauchy–Schwarz |
| Diagonal bound (7) | Rankin–Selberg absolute convergence, independent of GRH |
| Phase-resolved bridge (8)–(10) | Exact finite complex identities |
| Higher prime-power reduction | Elementary bound from known local exponent |
| Norm-twist averaged detector (14) | Derived using the compact-uniform shift isolation and explicit formula |
| Remote-pair suppression (16) | Independent finite Gaussian kernel/Rankin–Selberg estimate |
| Independent cross-prime upper bound (11) | **OPEN** |
| Localized near-diagonal correlation (17) | **OPEN**; target-preserving arithmetic route |
| Target-preserving trace/amplifier bridge | **OPEN**; quantify arithmetic moment and extraction cost independently |
| Langlands reciprocity | Not addressed |

The next formalization should parameterize the analytic interface in Section 1,
reuse the v6 finite sampling theorem unchanged, and verify the algebraic bridge
identities and diagonal estimate separately. Do not import a GRH theorem into
the dependency graph of the arithmetic bound. Compare the candidate arithmetic
transport with the existing `Bridge.lean`/`Witness.lean` interfaces, which
already mark their analytic inputs as hypotheses. The finite checks in
`check_automorphic_bridge.py` are regression checks, not asymptotic proofs.

## Sources and provenance

1. Akbar Akbari Esfahani, [Paper III v6, Spectral rigidity from finite samples](https://github.com/aakbarie/SPTB-RiemannHypothesis/blob/main/paper_spectral/Paper-III-v6.tex), Sections A–F; [Witness Functors](https://github.com/aakbarie/SPTB-RiemannHypothesis/blob/main/paper_witness/main.tex), finite observation, Hilbert witness and phase-lifted bridge sections.
2. Sug Woo Shin and Nicolas Templier, [Sato–Tate theorem for families and low-lying zeros of automorphic L-functions](https://arxiv.org/abs/1208.1945), Invent. Math. 203 (2016), §4.2 (local factors, analytic properties and admissible exponents), also §1.6 (zero symmetry).
3. Jeffrey C. Lagarias, [Li coefficients for automorphic L-functions](https://www.numdam.org/item/10.5802/aif.2311.pdf), Ann. Inst. Fourier 57 (2007), §2, especially Thm. 2.1 (analytic properties and zero counts); §3 and the explicit-formula discussion. Pure imaginary norm twists are covered by shifting the zeta variable.
4. For the absolute convergence of the Rankin–Selberg log derivative in $\Re s>1$, see the setup and (2.1) in [Euler–Stieltjes constants for Rankin–Selberg L-functions](https://hrcak.srce.hr/file/236106), with the standard unramified identity following by differentiating the local tensor-product factor.
5. William D. Banks, [The Alpöge–Claude proof of the Riemann hypothesis](https://arxiv.org/html/2612.09198v1), 5 December 2026. Consulted as a model for a covolume comparison, not used as a proof input.
6. John Baez, [Post-Millennium Problem 1](https://johncarlosbaez.wordpress.com/2026/12/25/post-millennium-problem-1/), 25 December 2026. Motivation for the normalized automorphic generalization.
