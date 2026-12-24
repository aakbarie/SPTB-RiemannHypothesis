# Research log | Quadratic closure for a = 2

Open problem. This entry separates the direct arithmetic signal from the response of the old projection. It gives an obstruction to overly strong contraction and an equivalent test at the logarithmic scale. It does **not** establish a positive uniform lower bound at that scale.

## Setup

Use unit-step functions in $L^2([1,\infty),dx/x^2)$ with weights $w_n=1/(n(n+1))$, $n=\lfloor x\rfloor$. Put $u_j(n)=(n\bmod j)/j$, $V_N=\operatorname{span}(u_2,\ldots,u_N)$ and let $P_N$ be its orthogonal projection. Write

$$
Q(n)=1_{n\equiv3\bmod4},\quad q=Q-u_2=-\chi_4/2,\quad
f_N=P_Nq,\quad r_N=q-f_N,\quad W_N=\|r_N\|^2.
$$

Here $\chi_4$ is the real primitive character modulo four. Centering leaves the residual unchanged for $N\ge2$. The question is whether $W_N\to0$. Define

$$
D_N=V_{2N}\ominus V_N,\qquad
\Delta_N=\|P_{D_N}Q\|^2=W_N-W_{2N}.
$$

For $N<j\le2N$ set $h_j=u_j-(N/j)u_N$, $v_j=(I-P_N)h_j$. Let $T,S$ be the Gram matrices of the $h_j,v_j$ respectively. Write $d_j=\langle q,h_j\rangle$, $b_j=\langle f_N,h_j\rangle$. The orthogonal projection equations give

$$
\Delta_N=(d-b)^t S^{-1}(d-b).
$$

### Recovering the coefficients of a direction in D

For $g=\sum_{j=2}^L a_j u_j$ set $g(0)=0$, $\nabla g(n)=g(n)-g(n-1)$. The slope term $\sum a_j/j$ in $\nabla g$ is constant. Divisor inversion kills it for $j>1$, giving

$$
a_j=-\sum_{m\mid j}\mu(j/m)\nabla g(m).
$$

This proves independence, hence the $v_j$ form a basis of $D_N$. Also

$$
\sum_{j=2}^L |a_j|\le L\sum_{m\le L}|\nabla g(m)|/m
\le 2\sqrt{2} L^{3/2}\|g\|.
$$

The last step uses Cauchy–Schwarz on $g(m)/m$ and $g(m-1)/m$ separately. For $g=\sum c_j v_j$ the coefficients above $N$ are exactly $c_j$, so $\|c\|_1\le8N^{3/2}\|g\|$.

### Direct signal, including its phase

Let $F(m)=\sum_{n\ge m}\chi_4(n)w_n$. Partial sums of the character over any interval have modulus at most one, so $|F(m)|\le w_m$. Since $h_j=(N/j)\lfloor n/N\rfloor-\lfloor n/j\rfloor$,

$$
d_j=\tfrac12\sum_{k\ge1}\big[F(kj)-(N/j)F(kN)\big],\quad
\|d\|_\infty\le\zeta(2)/N^2.
$$

To justify the exchange, truncate at $n\le X$. The missing tails in the floor expansions cost $O(Xw_{X+1})$ for fixed $N$. In particular $\|d\|_2^2\le\zeta(2)^2/N^3$.

There is an explicit leading term. Let $s_m$ repeat $(1,1,-1,-1)$ starting at residue 0. Then $\chi_4(m)=(s_m-s_{m+1})/2$. Summation by parts twice gives $F(m)=s_m/(2m^2)+O(m^{-3})$ since $s_m$ has bounded partial sums and $w_m-w_{m+1}$ decreases. With $B_r=\sum_{k\ge1}s_{kr}/k^2$, $Z=\zeta(2)$ and $G=\sum_{k\ge1}\chi_4(k)/k^2$,

$$
(B_0,B_1,B_2,B_3)=(Z,G-Z/8,-Z/2,-G-Z/8).
$$

For $4\mid N$, $t=j/N$, uniformly over the incoming layer,

$$
N^2d_j=\tfrac14(B_{j\bmod4}/t^2-Z/t)+O(N^{-1}).
$$

Thus $N^3\|d\|_2^2\to\sum_{r=0}^3\int_1^2(B_r/t^2-Z/t)^2\,dt/64>0$. The direct phases account for a precisely quantifiable signal.

### Does the inverse Gram matrix amplify this into the required gain?

By duality and the coefficient estimate,

$$
\sqrt{d^tS^{-1}d}
=\sup_{c\ne0}\frac{|c^td|}{\|\sum c_j v_j\|}
\le 8\zeta(2)/\sqrt N.
$$

Consequently, for $E_N=b^t S^{-1}b$,

$$
|\sqrt{\Delta_N}-\sqrt{E_N}|\le 8\zeta(2)/\sqrt N.
$$

This handles arbitrarily ill-conditioned directions simultaneously. It uses no zero information. The old projection enters through its correlations with the unprojected incoming cuts. Pairing it with the orthogonalized cuts instead would give zero identically.

An inverse-free sufficient test follows from $0<S\le T$ and $\operatorname{tr} T\le1$, since $h_j$ vanishes before $N$ and $|h_j|\le1$. Hence

$$
\Delta_N\ge(d-b)^tT^{-1}(d-b)\ge\|d-b\|_2^2
\ge(\|b\|_2-\zeta(2)N^{-3/2})_+^2.
$$

This gives an explicit lower bound at every scale. Its uniform size relative to $W_N/\log N$ remains open.

## Why a fixed fraction is impossible

This separate rate check uses one critical-line zero, with a local verification below. It assumes no statement about other zeros. For any such $\rho$ with $\beta(\rho)\ne0$, where $\beta=L(s,\chi_4)$, one has

$$
\liminf_{N\to\infty} W_N\log N
\ \ge\ \frac{|\beta(\rho)|^2}{12|\rho|^2}.
$$

Indeed the Mellin integral $\mathcal M g(s)=\int_1^\infty g(x)x^{-s-1}dx$ satisfies

$$
s\mathcal M u_j=(j^{-1}-j^{-s})\zeta(s),\qquad
s\mathcal M Q=\big((1-2^{-s})/2-4^{-s}\big)\zeta(s)-\beta(s)/2.
$$

Use the jumps at integers first for $\Re s>1$, then continue to $\Re s>0$ by boundedness. In particular $|\mathcal M r_N(\rho)|=|\beta(\rho)/(2\rho)|$. The coefficient estimate gives $\|r_N\|_\infty=O(N^{3/2})$ because $\|f_N\|\le\|q\|$. Truncate at $X=N^3(\log N)^2$. The omitted integral is $O(1/\log N)$, and Cauchy–Schwarz bounds the retained integral by $\sqrt{W_N\log X}$. This proves the claim.

### Short local check for the zero used here

The accompanying check.py evaluates six Euler–Maclaurin corrections at $x=64+a$ for Hurwitz zeta with parameter $a$. Put $s_0=1/2+14.13472514i$, $h=10^{-6}$. For $s_0,s_0\pm h$ the omitted remainder is bounded by

$$
\frac{4\cdot20^{12}}{6^{12}\cdot11\cdot64^{11}}<10^{-14}
$$

using the periodic Bernoulli bound $2\zeta(12)/(2\pi)^{12}$ after division by $12!$ and $|s+j|<20$ for $0\le j<12$. The finite evaluations with this allowance give

* $|\zeta(s_0)|<2\cdot10^{-9}$.
* The real part of the central difference quotient lies between 0.7832 and 0.7834.
* $\Re\beta(s_0)>1.87$ using $4^{-s}(\zeta(s,1/4)-\zeta(s,3/4))$.

On the disk of radius 0.2 about $s_0$, both functions have modulus below 60 by the fractional-part integral for zeta and the character partial-sum integral for beta. Cauchy's estimate on circles of radius 0.19 gives $|\zeta''|<3400$ and $|\beta'|<316$ within $10^{-5}$ of the center. Thus the derivative differs from the central difference by at most 0.0017. On the circle of radius $10^{-5}$ the linear term dominates the constant plus the Taylor remainder ($2\cdot10^{-9}+1700\cdot10^{-10}$). Rouché gives a unique zero inside. The zeta functional equation and conjugation force it onto the critical line, and beta is nonzero throughout. The script is a numerical interval check of the finite evaluations. The analytic bounds above are separate.

## Consequences for the requested lower bound

Write $R_N=\Delta_N\log N/W_N$ for dyadic $N$. The rate check implies

$$
\liminf R_N\le\log 2.
$$

Otherwise an eventual lower constant $c>\log2$ would give $W_{2^k}=O(k^{-c/\log 2})$ by multiplying the contraction factors, contradicting the lower bound. This also rules out any fixed positive fractional gain at every sufficiently large dyadic step.

At the viable scale, $|\sqrt{\Delta_N}-\sqrt{E_N}|\sqrt{\log N/W_N}=O(\log N/\sqrt N)$. Hence the normalized square roots have the same liminf. A positive liminf for either suffices for closure. Even the weaker divergence test

$$
\sum_{k\ge1} E_{2^k}/W_{2^k}=\infty
$$

is equivalent to closure. Indeed the differences of the square roots of the summands with $E$ and $\Delta$ are square summable by the rate check. The series for $\Delta/W$ diverges exactly when the product of $1-\Delta/W$ vanishes, since each $W_N>0$.

For the earlier accessible energy $A_N=\|P_{D_N}(Q1_{[1,4N)})\|^2$, truncation changes the square root by at most $1/(4\sqrt N)$ (the last unit interval of each four has at most a quarter of the block weight). Thus the same liminf and divergence tests apply. More generally a prefix ending at $M_N$ with $M_N/(\log N)^2\to\infty$ suffices for the liminf comparison by the crude $M_N^{-1/2}$ tail bound.

## Floating-point diagnostics

First three energy columns are multiplied by $\log N/W_N$. Raw uses $(d-b)^t T^{-1}(d-b)$. The last column is unscaled apart from the indicated power of $N$.

| N | Full gain | Raw | Squared Euclidean norm of b | $N^{3/2}\|d\|_2$ |
|---:|---:|---:|---:|---:|
| 512 | .742979 | .392333 | .001894 | .315689 |
| 1024 | .573750 | .276752 | .002671 | .316019 |
| 2048 | .656908 | .300805 | .001657 | .316184 |
| 4096 | .624429 | .288752 | .001359 | .316266 |

The analytic limit for the last column is about .31634743. The first three columns have no proven positive asymptotic floor. In particular, the inverse-free test loses substantial energy.

Reproduce on a Linux host with NumPy, SciPy, mpmath and a C++17 compiler. Run the following in this directory with several GB of available memory. The Gram generator writes binary doubles to standard output. The diagnostic checks selected entries against direct sums over a common period using digamma weights. These checks do not certify the dense solve.

```sh
g++ -O3 -std=c++17 -fopenmp gram.cpp -o /tmp/cut-gram
/tmp/cut-gram 8192 > /tmp/cut-gram.bin
OPENBLAS_NUM_THREADS=5 python overlap.py /tmp/cut-gram.bin
python check.py
```
