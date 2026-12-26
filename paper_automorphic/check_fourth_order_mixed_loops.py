"""Finite checks of FOURTH_ORDER_MIXED_LOOPS.md (standard library only)."""

from collections import defaultdict
from itertools import product
from math import erfc, exp, log, pi, sqrt, cos
import cmath
import unittest


def convolve(a, b):
    out = defaultdict(complex)
    for n, x in a.items():
        for m, y in b.items():
            out[n*m] += x*y
    return dict(out)


def power(a, j):
    out = {1: 1+0j}
    for _ in range(j):
        out = convolve(out, a)
    return out


def moment(a, j, S):
    """Exact finite Gaussian expansion, with floating-point eval."""
    p = power(a, j)
    val = sum((x*y.conjugate()*exp(-.5*S*S*log(n/m)**2)
               for n,x in p.items() for m,y in p.items()), 0j)
    assert abs(val.imag) <= 1e-8 * (1+abs(val.real))
    return sqrt(2*pi)*S*val.real


def mu(n):
    k = 0
    p = 2
    while p*p <= n:
        if n % (p*p) == 0:
            return 0
        if n % p == 0:
            k += 1
            n //= p
        p += 1
    if n > 1:
        k += 1
    return (-1)**k


def chi5(n):
    return (0, 1, 1j, -1j, -1)[n % 5]


def polynomial(U, V):
    return {n: complex(mu(n)*chi5(n))/sqrt(n)
            for n in range(U+1,V+1) if mu(n)*chi5(n) != 0}


def evalpoly(a, t):
    return sum(x*cmath.exp(-1j*t*log(n)) for n,x in a.items())


class MixedLoops(unittest.TestCase):
    def test_exact_arithmetic_rectangle_phase(self):
        for n, r, s in ((2,3,7),(7,11,13),(3,19,23)):
            for t in (0,.2,9.1):
                z = lambda d: mu(d)*chi5(d)*cmath.exp(-1j*t*log(d))
                loop = z(n)*z(n*r*s)*(z(n*r)*z(n*s)).conjugate()
                self.assertAlmostEqual(abs(loop-1),0,places=11)

    def test_fourth_expansion_and_partition(self):
        a = polynomial(2,14)
        S = 2.5
        four = sum(a[n]*a[m]*(a[u]*a[v]).conjugate()
                   *exp(-.5*S*S*log((n*m)/(u*v))**2)
                   for n,m,u,v in product(a,repeat=4))
        self.assertAlmostEqual(four.real*sqrt(2*pi)*S,moment(a,2,S),places=10)
        self.assertAlmostEqual(four.imag,0,places=11)
        p = power(a,2)
        out = dict.fromkeys(("same","near","remote"),0j)
        for n,x in p.items():
            for m,y in p.items():
                sep=abs(log(n/m))
                label="same" if n==m else ("near" if sep<.12 else "remote")
                out[label]+=x*y.conjugate()*exp(-.5*S*S*sep**2)
        self.assertAlmostEqual(sum(out.values()).real,four.real,places=11)
        self.assertAlmostEqual(out["same"].real,sum(abs(v)**2 for v in p.values()))

    def test_fourth_moment_amplification(self):
        for U,V in ((2,9),(5,14)):
            a=polynomial(U,V)
            B=log(V/U)
            A=sum(map(abs,a.values()))
            for R in (.15,.7,2,6):
                for k in (2,3,4,5):
                    S=sqrt(k)*R
                    bracket=sqrt((B+1)/pi)*sqrt(moment(a,2,S))+A*A*erfc(S)
                    upper=2*sqrt(pi)*R*bracket**k
                    self.assertLessEqual(moment(a,k,R),upper*(1+1e-9)+1e-10)

    def test_second_moment_amplification(self):
        U,V=2,10
        a=polynomial(U,V)
        B=log(V/U)
        A=sum(map(abs,a.values()))
        for R in (.15,1,5):
            for k in (2,3,4,5):
                S=sqrt(2*k)*R
                bracket=sqrt((B+2)/(2*pi))*sqrt(moment(a,1,S))+A*erfc(S)
                upper=2*sqrt(pi)*R*bracket**(2*k)
                self.assertLessEqual(moment(a,k,R),upper*(1+1e-9)+1e-10)

    def test_actual_coherent_prime_sector(self):
        # All primes in one residue class, with a logarithmic bin.
        primes=[p for p in range(1000,1250)
                if p%5==1 and all(p%d for d in range(2,int(sqrt(p))+1))]
        a={p:complex(mu(p)*chi5(p))/sqrt(p) for p in primes}
        self.assertGreater(len(a),2)
        S=.1/log(max(primes)/min(primes))
        bound=cos(.1)*sum(map(abs,a.values()))
        for i in range(-10,11):
            self.assertGreaterEqual(abs(evalpoly(a,S*i/10)),bound-1e-12)
        lower=2*S*exp(-.5)*bound**4
        self.assertGreaterEqual(moment(a,2,S),lower-1e-10)

    def test_cut_transport_and_summation_by_parts(self):
        # Real masses permit opposite-sign matching; make a virtual balancing endpoint.
        a,b=0.,3.
        x=[.2,.5,1.0,1.7,2.1]
        masses=[1.,-2.,.7,1.8,-.1]
        ending=sum(masses)
        pos=[[v,w] for v,w in zip(x,masses) if w>0]
        neg=[[v,-w] for v,w in zip(x,masses) if w<0]
        if ending>0:
            neg.append([b,ending])
        elif ending<0:
            pos.append([b,-ending])
        # Monotone matching of balanced masses.
        i=j=0
        cost=0.
        while i<len(pos) and j<len(neg):
            amount=min(pos[i][1],neg[j][1])
            cost+=amount*abs(pos[i][0]-neg[j][0])
            pos[i][1]-=amount
            neg[j][1]-=amount
            if pos[i][1]<1e-12: i+=1
            if neg[j][1]<1e-12: j+=1
        prefix=0.
        area=0.
        for l,w,r in zip(x,masses,x[1:]+[b]):
            prefix+=w
            area+=abs(prefix)*(r-l)
        self.assertAlmostEqual(cost,area,places=12)
        for t in (0,.2,3.,11.):
            direct=sum(w*cmath.exp(-1j*t*v) for v,w in zip(x,masses))
            prefix=0.
            integ=0j
            for l,w,r in zip(x,masses,x[1:]+[b]):
                prefix+=w
                integ+=prefix*((r-l) if t==0 else
                               (cmath.exp(-1j*t*r)-cmath.exp(-1j*t*l))/(-1j*t))
            anchor=ending*cmath.exp(-1j*t*b)+1j*t*integ
            self.assertAlmostEqual(abs(anchor-direct),0,places=12)
            self.assertLessEqual(abs(direct),abs(ending)+abs(t)*area+1e-12)

    def test_transport_fourth_bound(self):
        # Discrete real sign masses at logs of 2, 3, 5, 7, 11.
        a={2:1.,3:-.7,5:.4,7:-.9,11:.5}
        ns=sorted(a)
        f=0.
        cost=0.
        for n,m in zip(ns,ns[1:]):
            f+=a[n]
            cost+=abs(f)*log(m/n)
        unmatched=abs(sum(a.values()))
        for S in (.2,1,4):
            upper=(sqrt(2*pi)*S)**.25*(unmatched+3**.25*S*cost)
            self.assertLessEqual(moment(a,2,S)**.25,upper+1e-10)


if __name__=="__main__":
    unittest.main(verbosity=2)
