#!/usr/bin/env python3
"""Finite regression checks for the automorphic detector and bridge draft.

Requires Python 3, numpy, mpmath. No claims of rigorous numerical enclosures,
asymptotic control, or proof verification; no use of GRH. Run directly.
"""
import cmath
import math
import unittest

import mpmath as mp
import numpy as np


def merge_energy(leaves):
    """Return the singleton energy, signed increments, and final energy."""
    cells = list(leaves)
    if not cells:
        return 0.0, [], 0.0
    initial = sum(abs(z) ** 2 for z in cells)
    increments = []
    while len(cells) > 1:
        nxt = []
        for k in range(0, len(cells) - 1, 2):
            a, b = cells[k], cells[k + 1]
            increments.append(2 * (a * b.conjugate()).real)
            nxt.append(a + b)
        if len(cells) % 2:
            nxt.append(cells[-1])
        cells = nxt
    return initial, increments, abs(cells[0]) ** 2


def K(x):
    return mp.exp(-x * x / 4) / (2 * mp.sqrt(mp.pi))


def H(x, s):
    v = s - mp.mpf('0.5')
    return mp.exp(v * v + v * x)


def gamma_correction(x, mu, Q=1):
    """Section 2 equation (2), one Gamma_R factor, evaluated on R_+."""
    x = mp.mpf(x)
    mu = mp.mpc(mu)
    a = (mp.mpf('0.5') + mu) / 2
    base = K(x)

    def integrand(u):
        if u == 0:
            return base * (-1 + a - x / 4)
        b = (x / 4 - a) * u - u * u / 16
        # expm1 maintains cancellation as u approaches zero.
        if u < mp.mpf('0.01'):
            return base * (mp.expm1(-u) - mp.expm1(b)) / (-mp.expm1(-u))
        return base * (mp.exp(-u) - mp.exp(b)) / (-mp.expm1(-u))

    integral = mp.quad(integrand, [0, 1, 4, 8, 16, 32, mp.inf])
    return (mp.log(Q) - mp.log(mp.pi) - mp.euler) * base / 2 + integral / 2


def prime_power_data(limit):
    isprime = np.ones(limit + 1, dtype=bool)
    isprime[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if isprime[p]:
            isprime[p * p::p] = False
    ns = []
    cs = []
    for raw_p in np.flatnonzero(isprime):
        p = int(raw_p)
        n = p
        while n <= limit:
            ns.append(n)
            cs.append(math.log(p))
            n *= p
    return np.array(ns, dtype=np.float64), np.array(cs, dtype=np.float64)


class TestBridge(unittest.TestCase):
    def setUp(self):
        mp.mp.dps = 45

    def test_tree_telescoping_and_phase_covariance(self):
        leaves = [1 + 2j, -3j, 2 - 1j, -0.4 + 0.8j, 2.1j]
        d, increments, root = merge_energy(leaves)
        pair = 2 * sum((a * b.conjugate()).real
                       for i, a in enumerate(leaves) for b in leaves[i+1:])
        self.assertAlmostEqual(sum(increments), pair, places=12)
        self.assertAlmostEqual(root, d + sum(increments), places=12)
        self.assertAlmostEqual(root, abs(sum(leaves)) ** 2, places=12)
        phase = cmath.exp(0.7j)
        _, changed, root2 = merge_energy([z * phase for z in leaves])
        self.assertAlmostEqual(root, root2, places=12)
        np.testing.assert_allclose(changed, increments, atol=1e-12)

    def test_phase_blindness_counterexample(self):
        m = 128
        coherent = [1 / math.sqrt(m)] * m
        alternating = [(-1) ** j / math.sqrt(m) for j in range(m)]
        d1, _, r1 = merge_energy(coherent)
        d2, _, r2 = merge_energy(alternating)
        self.assertAlmostEqual(d1, 1.0, places=12)
        self.assertAlmostEqual(d1, d2, places=12)
        self.assertAlmostEqual(r1, m, places=12)
        self.assertEqual(r2, 0)

    def test_twist_average_does_not_bound_target(self):
        # 31 is prime; 3 is a primitive root. The entire nonzero residue
        # group shows a target channel with maximal extraction loss.
        q = 31
        residues = [pow(3, k, q) for k in range(q - 1)]
        self.assertEqual(len(set(residues)), q - 1)
        z = np.ones(q - 1) / np.sqrt(q - 1)
        values = np.fft.fft(z)
        self.assertAlmostEqual(np.mean(np.abs(values) ** 2), 1, places=12)
        self.assertAlmostEqual(abs(values[0]) ** 2, q - 1, places=12)

    def test_norm_twist_gaussian_energy(self):
        # Exact transform identity (15), with complex prime-like phases.
        x = [mp.mpf('0.1'), mp.mpf('0.24'), mp.mpf('1.5')]
        a = [mp.mpc(1, 2), mp.mpc(-3, 1), mp.mpc('0.4', '-0.5')]
        T = mp.mpf('1.7')
        def f(tau):
            return mp.exp(-tau*tau/(2*T*T)) * abs(sum(
                c*mp.exp(-1j*tau*y) for c, y in zip(a, x)))**2
        direct = mp.quad(f, [-mp.inf, 0, mp.inf])
        kernel = mp.sqrt(2*mp.pi)*T*sum(
            c*d.conjugate()*mp.exp(-T*T*(y-z)**2/2)
            for c,y in zip(a,x) for d,z in zip(a,x))
        self.assertLess(abs(direct-kernel), mp.mpf('1e-35'))
        self.assertGreater(direct, 0)

    def test_pole_reference_integral(self):
        x, tau = mp.mpf('2.1'), mp.mpf('0.7')
        a = mp.mpf('0.5') - 1j * tau
        whole = mp.quad(lambda y: mp.exp(a * y) * K(x - y), [-mp.inf, 0, mp.inf])
        self.assertLess(abs(whole - H(x, 1 - 1j * tau)), mp.mpf('1e-35'))
        # Finite unit-cell reference energy is bounded by integral of K^2.
        cells = [mp.quad(lambda t: t ** (-mp.mpf('0.5') - 1j*tau) * K(x-mp.log(t)),
                         [n, n+1]) for n in range(1, 41)]
        cap = 1 / (2 * mp.sqrt(2 * mp.pi))
        self.assertLess(sum(abs(b) ** 2 for b in cells), cap)

    def test_complex_explicit_formula_shifted_zeta(self):
        # Norm twist tau=14 brings the first known critical-line zero into
        # the Gaussian passband; a complex/non-self-dual regression test.
        # The prime sum is truncated for numerical purposes (not the asymptotic
        # Paper III window); the finite check uses a generous float tolerance.
        x, tau = 1.5, 14
        n, c = prime_power_data(1_000_000)
        logn = np.log(n)
        weight = c / np.sqrt(n) / (2 * np.sqrt(np.pi))
        def prime_sum(t, twist):
            return np.sum(weight * np.exp(-(t-logn)**2/4 - 1j*twist*logn))
        main = H(x, 1-1j*tau) + H(x, -1j*tau)
        observed = main + gamma_correction(x, 1j*tau) + gamma_correction(-x, -1j*tau)
        observed -= complex(prime_sum(x, tau)) + complex(prime_sum(-x, -tau))
        # The first few known zeta zeros suffice at this particular Gaussian
        # width. This is not a claim about all zeros or a certified tail bound.
        zeros = [mp.zetazero(j) for j in range(1, 4)]
        expected = sum(H(x, z-1j*tau) + H(x, z.conjugate()-1j*tau) for z in zeros)
        self.assertLess(abs(observed - expected), mp.mpf('2e-7'))
        print(f"\nshifted-zeta observed={complex(observed):.10g}, expected={complex(expected):.10g}, discrepancy={float(abs(observed-expected)):.3g}")


if __name__ == '__main__':
    unittest.main(verbosity=2)
