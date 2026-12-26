"""Finite checks for SIGNED_CUT_CANCELLATION.md (standard library only)."""
from itertools import combinations
from collections import defaultdict
from math import prod, sqrt, log, floor, gcd
import unittest


def mobius_sieve(n):
    vals = [1]*(n+1)
    vals[0] = 0
    for p in range(2, n+1):
        # Trial primality is enough for the deliberately modest finite tests.
        if any(p%d == 0 for d in range(2, int(sqrt(p))+1)):
            continue
        for v in range(p, n+1, p):
            vals[v] *= -1
        for v in range(p*p, n+1, p*p):
            vals[v] = 0
    return vals


def chi4(n):
    return (0, 1, 0, -1)[n % 4]


def chi5(n):
    return (0, 1, 1j, -1j, -1)[n % 5]


def subsets(p):
    return [frozenset(s) for k in range(len(p)+1)
            for s in combinations(p,k)]


def pattern(n, p):
    return frozenset(r for r in p if n % r == 0)


def refinement_cost(p):
    return prod(1+2/sqrt(r)+2/r for r in p)


class SignedCutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mu = mobius_sieve(5000)

    def test_divisibility_cut_expansion_and_bound(self):
        for q,chi in ((4,chi4),(5,chi5)):
            for x in (50,250,900):
                for d in (1,2,3,5,6,7,15,21,35):
                    direct=sum(self.mu[n]**2*chi(n) for n in range(d,x+1,d))
                    expanded=0j
                    for a in range(1,int(sqrt(x//d))+1):
                        if gcd(a,d)!=1:
                            continue
                        inner=sum(chi(l) for l in range(1,x//(d*a*a)+1)
                                  if gcd(l,d)==1)
                        expanded+=chi(d)*self.mu[a]*chi(a)**2*inner
                    self.assertAlmostEqual(abs(direct-expanded),0)
                    primes=[p for p in (2,3,5,7) if d%p==0]
                    bound=q*sqrt(x/d)*prod(1+1/sqrt(p) for p in primes)
                    self.assertLessEqual(abs(direct),bound+1e-12)

    def test_joint_boolean_inversion_and_cancellation(self):
        p=(2,3,5,7,11)
        pats=subsets(p)
        values={P:(-1 if len(P)%2 else 1)*complex(0,1)**(sum(P)%4)
                for P in pats}
        g={D:sum((-1)**len(D-J)*values[J] for J in subsets(tuple(D)))
           for D in pats}
        for P in pats:
            self.assertEqual(sum(g[D] for D in pats if D<=P),values[P])
            self.assertLessEqual(abs(g[P]),2**len(P))
        x=1000
        direct=sum(self.mu[n]**2*chi5(n)*values[pattern(n,p)]
                   for n in range(1,x+1))
        expanded=sum(g[D]*sum(self.mu[n]**2*chi5(n)
                              for n in range(prod(D),x+1,prod(D)))
                     for D in pats)
        self.assertAlmostEqual(abs(direct-expanded),0)
        self.assertLessEqual(abs(direct),5*sqrt(x)*refinement_cost(p))

    def test_all_cell_total_variation(self):
        p=(2,3,5,7,11,13,17)
        U,V=400,2000
        cells=defaultdict(complex)
        for n in range(U+1,V+1):
            cells[pattern(n,p)]+=self.mu[n]**2*chi5(n)/sqrt(n)
        tv=sum(map(abs,cells.values()))
        # Explicit phase function attaining the total variation.
        G={P:(z.conjugate()/abs(z) if z else 0) for P,z in cells.items()}
        val=sum(self.mu[n]**2*chi5(n)*G[pattern(n,p)]/sqrt(n)
                for n in range(U+1,V+1))
        self.assertAlmostEqual(abs(val-tv),0,places=11)
        bound=5*refinement_cost(p)*(2+.5*log(V/U))
        self.assertLessEqual(tv,bound)

    def test_actual_inverse_mixed_determinant(self):
        p=(2,3,5,7,11)
        U,V=100,4000
        tables=defaultdict(lambda:[0.,0.,0.,0.])
        for n in range(U+1,V+1):
            if self.mu[n]==0 or chi4(n)==0:
                continue
            P=pattern(n,p)
            large_parity=self.mu[n]*(-1)**len(P)
            j=(0 if large_parity==1 else 2)+(0 if chi4(n)==1 else 1)
            tables[P][j]+=1/sqrt(n)
        F=sum(self.mu[n]*chi4(n)/sqrt(n) for n in range(U+1,V+1))
        marginal=0.
        interaction=0.
        tv=0.
        for P,(a,b,c,d) in tables.items():
            W=a+b+c+d
            L=a+b-c-d
            C=a+c-b-d
            Q=a-b-c+d
            self.assertAlmostEqual(W*Q-L*C,4*(a*d-b*c),places=10)
            marginal+=(-1)**len(P)*L*C/W
            interaction+=(-1)**len(P)*4*(a*d-b*c)/W
            tv+=abs(C)
        self.assertAlmostEqual(F,marginal+interaction,places=10)
        self.assertLessEqual(abs(marginal),tv+1e-12)

    def test_small_switch_cost_threshold(self):
        for i,j in ((101,103),(84,90),(505,510),(119,154)):
            g=gcd(i,j)
            self.assertGreaterEqual(abs(log(i/j))+1e-12,1/max(i//g,j//g))
        # With reduced parts bounded by R, the transported mass is <= R*cost.
        edges=[(100,105,.3),(84,90,.7),(55,60,1.1)]
        R=max(max(i//gcd(i,j),j//gcd(i,j)) for i,j,w in edges)
        cost=sum(w*abs(log(i/j)) for i,j,w in edges)
        self.assertLessEqual(sum(w for i,j,w in edges),R*cost+1e-12)

    def test_hyperbola_identity_and_forcing(self):
        nmax=5000
        for q,chi in ((4,chi4),(5,chi5)):
            C=[0j]*(nmax+1)
            M=[0j]*(nmax+1)
            for n in range(1,nmax+1):
                C[n]=C[n-1]+chi(n)
                M[n]=M[n-1]+self.mu[n]*chi(n)
            for x in (1,2,3,7,20,100,123,999,4999):
                r=int(sqrt(x))
                first=sum(self.mu[d]*chi(d)*C[x//d] for d in range(1,r+1))
                second=sum(chi(n)*M[x//n] for n in range(1,r+1))
                self.assertAlmostEqual(abs(first+second-M[r]*C[r]-1),0)
                R=1-first+M[r]*C[r]
                self.assertAlmostEqual(abs(second-R),0)
                self.assertLessEqual(abs(R),1+2*q*sqrt(x))

    def test_logarithmic_window_coverage(self):
        for j in (10_000,12345,100_000,234567,10**7,10**9):
            k=1
            while floor(log(j*k))>k:
                k+=1
            self.assertEqual(floor(log(j*k)),k)
            N=j*k
            logU=(1-1/k**2)*j
            logV=(1/k+1/k**2)*N+3*sqrt(N)
            self.assertEqual(N/k,j)
            self.assertLessEqual(logU,j-1)
            self.assertGreaterEqual(logV,j+1)


if __name__=="__main__":
    unittest.main(verbosity=2)
