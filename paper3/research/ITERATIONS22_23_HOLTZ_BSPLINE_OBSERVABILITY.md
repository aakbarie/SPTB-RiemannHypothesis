# Paper III — Iterations 22–23: signed arithmetic observability through B-splines

**Research draft, 2026-12-05. Not an independent proof of RH.** This is a self-contained bridge note, not a modification of the Lean pilot in PR #5. It relies on Olga Holtz, *The Riemann Hypothesis for humans*, arXiv:2612.03144, especially Lemmas 2.1, 3.1, equation (4), and condition (A). https://arxiv.org/abs/2612.03144 . Paper III context: Iterations 19–21 on branch paper3-lean-metric-rigidity. No new Lean verification.

## 1. Iteration 22 recap and scope

Fix Q=18480 and an admissible prime d congruent to 9239 mod Q. Set w(n)=Lambda(n)(1-chi_d(n))1_{n=1 mod Q}, m=1/phi(Q), and let c be the uniquely specified centering constant in Holtz (1). Set A(x)=sum_{n<=x}w(n)(x/n-1), R(x)=A(x)/x-m log x-c, a(t)=exp(t/2)R(exp t). For t>=0,

z(t)=exp(-t/2) int_1^{exp t} R(y)dy = int_0^t exp(-(t-u)/2)a(u)du.

Thus z'+z/2=a, z(0)=0, and int_0^L a^2=int_0^L (z')^2+(1/4)int_0^L z^2+z(L)^2/2. The weighted Riesz ramp B(x)=sum_{n<=x}w(n)(1-n/x) satisfies B(exp t)=A(exp t)-2 int_0^t exp(-(t-u))A(exp u)du. These identities do not bound the arithmetic input.

For a fixed nondegenerate D-by-D local pairing on the prescribed lattices, let mu_1<=...<=mu_D denote its elementary-divisor valuations, normalized by v(p)=1. The log norm of the exterior n-pairing is ell_n=-log(p)sum_{k<=n}mu_k. For 0<n<D, ell_n/n-ell_D/D=((D-n)/D)log(p)(mean(mu_{n+1:D})-mean(mu_{1:n})). The spread is nonnegative. This isolates the rank deficit but does not license changing the chosen source rank, lattices, twists or tests in Holtz's arithmetic construction. It is not a proof of the bound in (A), nor of a compatible positive operator metric.

## 2. New theorem: exact discrete spline criterion

Let r_j=4j^3 R(j^4), t_j=4 log j, and q(t)=exp(-t/2)sum_{t_j<=t}r_j for t>=0, extended by zero for t<0. Fix an integer p>=0 and h>0, independent of t. Let b_h=1_[0,h]/h and K=b_h^{*(p+1)}, supported in [0,H], H=(p+1)h. Then K>=0 and int K=1. Define q_K=K*q.

**Sufficient condition for RH:** For every epsilon>0 and every admissible d, suppose q_K(t)<=C_{d,epsilon}exp(epsilon t) for all sufficiently large t. As in Holtz's theorem it suffices to have, for each epsilon, a set of admissible d containing Z^{1-o(1)} primes in (Z,2Z] along an unbounded sequence of Z. The same fixed p,h can be used throughout; constants can depend on them.

Proof. Set D_d(s)=sum_{j>=1}4j^{3-4s}R(j^4). Holtz Lemma 2.1 says D_d-M_d extends holomorphically to Re(s)>1/2, where M_d is the Mellin transform of R. For Re(lambda)>1/2, direct integration (absolute convergence) gives Q_d(lambda)=D_d(lambda+1/2)/(lambda+1/2). Also Khat(lambda)=((1-exp(-h lambda))/(h lambda))^{p+1}, with removable value 1 at zero. Thus the transform of q_K is Khat(lambda)Q_d(lambda), meromorphic in Re(lambda)>0, with no kernel zeros there. The factor Khat is strictly positive at every positive real lambda.

Suppose zeta(rho)=0 with beta=Re(rho)>1/2. Choose epsilon<beta-1/2 and a good d using Holtz Lemma 3.1 and the density hypothesis. Then D_d has a genuine pole at rho, is regular at 1, and at any real pole v in [beta,1) its residue is N/(phi(Q)v(1-v))>0, with N the total multiplicity of the untwisted zeros. (The twisted functions have no zeros at rho or along [beta,1].) The transform of q_K therefore has a pole at rho-1/2 and positive residue at every possible real pole in [beta-1/2,1/2). Increasing C to cover the initial compact interval gives g(t)=C exp(epsilon t)-q_K(t)>=0 for t>=0. Its Laplace transform is C/(lambda-epsilon)-Khat(lambda)Q_d(lambda). Its abscissa of convergence lies in [beta-1/2,1/2]. Landau's nonnegative-transform theorem forces a real singularity there. Regularity at 1/2 excludes that endpoint; at any other possible singularity the residue is strictly negative, contradicting the nonnegative transform on its real convergence interval. Thus no such rho exists; zeta's functional equation gives RH. QED, conditional on Holtz's stated lemmas.

This replaces interpolation entirely. Define W(v)=0 for v<=0 and W(v)=int_0^{min(v,H)}exp(u/2)K(u)du otherwise. Exact finite sum:

q_K(t)=exp(-t/2)sum_{t_j<=t} r_j W(t-t_j).

W is nonnegative, nondecreasing, bounded and globally Lipschitz for fixed p,h (including p=0). There is no quadrature or interpolation error.

## 3. Arithmetic target: spline-weighted condition (A)

Under Holtz's same-column upper and lower estimates (10)–(11), auxiliary scale removal and stated error control, set E_j=R_{n_x}/(n_x m_x a_x B_{0,x}) at x=j^4, with the symbols here denoting Holtz's arithmetic parameters (not the mean m above). Those estimates imply R_d(j^4)<=E_j+O_{d,alpha}(j^{-2+20alpha}) for each sufficiently small fixed alpha>0, since F/(m_x a_x B_0)<=O(x^{-1/2+5alpha}); the auxiliary error O(x^-2) is absorbed. All arithmetic choices must be fixed at each scale independently of endpoint t.

By nonnegativity of W, a sufficient new arithmetic hypothesis is

exp(-t/2) sum_{j>=j0,t_j<=t}4j^3 E_j W(t-t_j) <= C_{d,alpha} exp(5alpha t).

The accumulated error is O(exp(5alpha t)), using W bounded and sum_{j<=exp(t/4)}j^{1+20alpha}=O(exp((1/2+5alpha)t)). Initial finitely many terms contribute O(exp(-t/2)). Arbitrarily small alpha gives the hypothesis in section 2. This is a filtered alternative to (A); the unfiltered (A) implies it by positive convolution, but no bound for the actual E_j is proved here. Smoothing alone does not estimate class groups, Selmer groups, denominators, or theta-lift minors.

## 4. What the filter can and cannot do

For an abstract signed sequence, take r_J=J^3 and r_{J+1}=-J^3 for J=2^k, k>=2, with other entries zero. At t=4 log J the raw q is J, so the one-sided subexponential estimate fails. The filtered contribution of each pair is exp(-t/2)J^3[W(t-4log J)-W(t-4log(J+1))]. It is bounded by 4 Lip(W) exp(-t/2)J^2 and vanishes outside [4log J,4log(J+1)+H]. Only boundedly many dyadic J overlap for fixed H. Consequently q_K is bounded. This proves strict weakening for unrestricted signed sequences, not for the actual arithmetic sequence.

For an exponential mode exp(lambda t) with Re(lambda)>0, beyond the start transient the gain is Khat(lambda) != 0; a real positive drift retains its growth exponent. Quantitatively |Khat(lambda)| >= ((1-exp(-h Re(lambda)))/(h|lambda|))^{p+1}. No uniform lower bound over unbounded imaginary frequencies or Re(lambda) approaching zero is claimed. Increasing p or h can impair conditioning; fixed parameters are essential to the proof. Neither an invariant positive metric nor a new RH proof follows.

## 5. Finite computational evidence

Cubic kernel, h=0.3; independently evaluated SciPy B-spline quadrature versus analytic transform: maximum absolute error 5.58e-16 over three test frequencies (including a near-alias). Actual admissible d=9239, Q=18480, 48^4=5,308,416 cutoff, 41 nonzero weighted prime powers. Direct impulse sum versus convolution with explicit breakpoints: max absolute discrepancy 1.78e-15 over three time points. Centering constant set to zero solely to test algebra, not to test the RH criterion. Sparse signed pair J=256,4096,65536,1048576: raw peak J, numerical max single-pair filtered values approximately 8.8341, 8.8856, 8.8887, 8.8889. These finite double-precision checks do not certify analytic proofs or asymptotic bounds.

## 6. Next research gate

Investigate whether the smooth positive endpoint weights admit a summation-by-parts or cross-scale arithmetic estimate for E_j that is genuinely easier than Holtz (A). Derive it from actual theta-lift lattices and congruence/Selmer estimates, not from generic filter positivity. Review all quantifiers, independently check this analytic proof, and only then consider formalization. No changes to PR #5 or its verification evidence.
