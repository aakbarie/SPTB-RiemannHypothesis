"""Finite regression tests for NEAR_DIAGONAL_BRIDGE.md.

These tests exercise exact algebra and finite bounds, not the analytic
asymptotic estimates or GRH. Run with Python 3, standard library only.
"""

from collections import Counter, defaultdict
from itertools import product
from math import comb, exp, log, prod, sqrt
import cmath
import unittest


def convolution(a, b, nmax):
    out = [0] * (nmax + 1)
    for d in range(1, nmax + 1):
        if a[d] == 0:
            continue
        for e in range(1, nmax // d + 1):
            if b[e] != 0:
                out[d * e] += a[d] * b[e]
    return out


def identity(nmax):
    return [0, 1] + [0] * (nmax - 1)


def power(a, k, nmax):
    out = identity(nmax)
    for _ in range(k):
        out = convolution(out, a, nmax)
    return out


def inverse(a, nmax):
    assert a[1] == 1
    out = identity(nmax)
    for n in range(2, nmax + 1):
        out[n] = -sum(a[d] * out[n // d]
                      for d in range(2, n + 1) if n % d == 0)
    return out


def prime_power_log_coefficients(nmax, chi):
    """Log-derivative coefficients of a Dirichlet L-function."""
    c = [0j] * (nmax + 1)
    for p in range(2, nmax + 1):
        if any(p % d == 0 for d in range(2, int(sqrt(p)) + 1)):
            continue
        q = p
        while q <= nmax:
            c[q] = chi(q) * log(p)
            q *= p
    return c


def pair_energy(tuples, weights, T, delta, r):
    """Four disjoint masks, excluding the common sqrt(2*pi)*T factor."""
    groups = dict.fromkeys(("same", "remote", "low", "high"), 0j)
    for t, w in zip(tuples, weights):
        for u, v in zip(tuples, weights):
            sep = abs(log(prod(t) / prod(u)))
            h = sum(x != y for x, y in zip(t, u))
            if prod(t) == prod(u):
                label = "same"
            elif sep >= delta:
                label = "remote"
            elif h <= r:
                label = "low"
            else:
                label = "high"
            groups[label] += w * v.conjugate() * exp(-0.5 * (T * sep)**2)
    return groups


class InverseBridgeTests(unittest.TestCase):
    def test_exact_generic_convolution_identity(self):
        nmax = 180
        a = [0, 1] + [(n * n + 3 * n) % 7 - 3 for n in range(2, nmax + 1)]
        c = [0, 0] + [n % 5 - 2 for n in range(2, nmax + 1)]
        m = inverse(a, nmax)
        self.assertEqual(convolution(a, m, nmax), identity(nmax))
        g = convolution(a, c, nmax)
        for U in (2, 3, 6):
            M = [v if n <= U else 0 for n, v in enumerate(m)]
            b = [x - y for x, y in zip(identity(nmax), convolution(a, M, nmax))]
            self.assertTrue(all(v == 0 for v in b[:U + 1]))
            self.assertEqual(b, convolution(a, [x-y for x,y in zip(m,M)], nmax))
            for k in range(1, 5):
                restored = convolution(c, power(b, k, nmax), nmax)
                for j in range(1, k + 1):
                    term = convolution(power(M, j, nmax),
                                       power(a, j - 1, nmax), nmax)
                    term = convolution(term, g, nmax)
                    restored = [x + (-1)**(j-1)*comb(k,j)*y
                                for x,y in zip(restored,term)]
                self.assertEqual(restored, c)

    def test_actual_complex_character(self):
        nmax = 240
        chi = lambda n: (0, 1, 1j, -1j, -1)[n % 5]
        a = [chi(n) for n in range(nmax + 1)]
        m = inverse(a, nmax)
        c = prime_power_log_coefficients(nmax, chi)
        g = [0] + [a[n] * log(n) for n in range(1, nmax + 1)]
        self.assertLess(max(abs(x-y) for x,y in zip(convolution(a,c,nmax),g)),1e-10)
        for U in (3, 7, 11):
            M = [v if n <= U else 0 for n,v in enumerate(m)]
            b = [x-y for x,y in zip(identity(nmax),convolution(a,M,nmax))]
            self.assertTrue(all(v == 0 for v in b[:U+1]))
            for k in (1,2,3):
                restored = convolution(c,power(b,k,nmax),nmax)
                for j in range(1,k+1):
                    term = convolution(convolution(power(M,j,nmax),
                                       power(a,j-1,nmax),nmax),g,nmax)
                    restored = [x+(-1)**(j-1)*comb(k,j)*y
                                for x,y in zip(restored,term)]
                self.assertLess(max(abs(x-y) for x,y in zip(restored,c)),1e-9)

    def test_inverse_only_factorization_and_character_phase(self):
        nmax = 600
        chi = lambda n: (0, 1, 1j, -1j, -1)[n % 5]
        a = [chi(n) for n in range(nmax + 1)]
        c = prime_power_log_coefficients(nmax, chi)
        m = inverse(a, nmax)
        U, k = 3, 3
        m_tail = [v if n > U else 0 for n,v in enumerate(m)]
        b = convolution(a,m_tail,nmax)
        R = convolution(c,power(b,k,nmax),nmax)
        P = power(m_tail,k,nmax)
        A = convolution(c,power(a,k,nmax),nmax)
        self.assertLess(max(abs(x-y) for x,y in
                        zip(R,convolution(A,P,nmax))),1e-9)
        # (B12) exactly, including the zero character values.
        def mu_square(n):
            return int(all(n % (p*p) != 0
                           for p in range(2,int(sqrt(n))+1)))
        def liouville(n):
            count = 0
            for p in range(2,n+1):
                while n % p == 0:
                    n //= p
                    count += 1
            return (-1)**count
        eligible = [0]+[mu_square(n) if n>U else 0
                        for n in range(1,nmax+1)]
        counts = power(eligible,k,nmax)
        self.assertTrue(all(P[n] == chi(n)*liouville(n)*counts[n]
                            for n in range(1,nmax+1)))


class RefinedWitnessTests(unittest.TestCase):
    def setUp(self):
        self.tuples = list(product((2,3), (5,7,8), (5,7,8)))
        self.weights = [complex((i%5)-2, (i%3)-1)/sqrt(prod(t))
                        for i,t in enumerate(self.tuples)]

    def test_phase_lift_pushforward(self):
        compressed = defaultdict(complex)
        for t,w in zip(self.tuples,self.weights):
            compressed[prod(t)] += w
        for tau in (0, .4, 2.1, 15):
            a = sum(w*cmath.exp(-1j*tau*log(prod(t)))
                    for t,w in zip(self.tuples,self.weights))
            b = sum(w*cmath.exp(-1j*tau*log(n)) for n,w in compressed.items())
            self.assertAlmostEqual(abs(a-b),0,places=12)

    def test_exact_pair_partition(self):
        T = 2
        groups = pair_energy(self.tuples,self.weights,T,.25,1)
        reference = sum(w*v.conjugate()*exp(-T*T*log(prod(t)/prod(u))**2/2)
                        for t,w in zip(self.tuples,self.weights)
                        for u,v in zip(self.tuples,self.weights))
        self.assertAlmostEqual(abs(sum(groups.values())-reference),0,places=12)
        self.assertAlmostEqual(reference.imag,0,places=12)
        self.assertGreaterEqual(reference.real,-1e-12)

    def test_fiber_degree_and_hamming_schur(self):
        diagonal = sum(abs(w)**2 for w in self.weights)
        counts = Counter(map(prod,self.tuples))
        max_fiber = max(counts.values())
        for rel,degree_bound in (
            (lambda t,u: prod(t)==prod(u),max_fiber),
            (lambda t,u: sum(x!=y for x,y in zip(t,u)) <= 1,
             2**3*8),
        ):
            degree = max(sum(rel(t,u) for u in self.tuples) for t in self.tuples)
            value = sum(abs(w*v) for t,w in zip(self.tuples,self.weights)
                        for u,v in zip(self.tuples,self.weights) if rel(t,u))
            self.assertLessEqual(degree,degree_bound)
            self.assertLessEqual(value,degree*diagonal+1e-12)

    def test_disjoint_prime_coherent_stress(self):
        # Distinct products from disjoint prime sets; no automorphic claim.
        sets = ((101,103,107), (109,113,127), (131,137,139), (149,151,157))
        witnesses = [(2,)+t for t in product(*sets)]
        size = len(witnesses)
        weights = [1/sqrt(size)+0j]*size
        self.assertEqual(len(set(map(prod,witnesses))),size)
        self.assertAlmostEqual(sum(abs(w)**2 for w in weights),1)
        logs = [log(prod(t)) for t in witnesses]
        T = 1/(max(logs)-min(logs))
        groups = pair_energy(witnesses,weights,T,2/T,1)
        total = sum(groups.values()).real
        # Every pair kernel is >= exp(-1/2). Low-order degree is 1+4*2.
        self.assertGreaterEqual(total,exp(-.5)*size-1e-10)
        self.assertLessEqual(groups["same"].real+groups["low"].real,9+1e-10)
        self.assertGreater(groups["high"].real,groups["low"].real)

    def test_balanced_support_budget(self):
        # Test in log coordinates, avoiding astronomically large integers.
        for N in (10_000, 1_000_000, 1_000_000_000):
            k = int(log(N))
            u = (1-1/k**2)*N/k
            top = N+3*sqrt(N)
            self.assertAlmostEqual(top-k*u,N/k**2+3*sqrt(N),places=6)
            self.assertAlmostEqual(top-(k-1)*u,
                (1/k+1/k**2-1/k**3)*N+3*sqrt(N),places=6)


if __name__ == "__main__":
    unittest.main(verbosity=2)
