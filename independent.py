"""Direct diagonalization, parity-sector Fock-space check, and randomized finite-length curves."""
import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc


def matrix(mu, links):
    return np.diag(mu) + np.diag(links, 1)


def fock_gap(mu, links):
    # H=sum mu_i (n_i-1/2) + sum h_i/2 (c_i-dagger-c_i)(c_{i+1}+c_{i+1}-dagger).
    # In the occupation basis the off-diagonal matrix element flips adjacent bits.
    n = len(mu)
    levels = []
    for parity in [0, 1]:
        states = [k for k in range(1 << n) if k.bit_count() % 2 == parity]
        pos = {k: i for i, k in enumerate(states)}
        H = np.zeros((len(states), len(states)))
        for i, k in enumerate(states):
            H[i, i] = sum(v*((k >> j & 1)-0.5) for j, v in enumerate(mu))
            for j, h in enumerate(links):
                H[i, pos[k ^ (3 << j)]] = 0.5*h
        levels.append(np.linalg.eigvalsh(H)[0])
    return levels[1] - levels[0]


def gaps(samples):
    batch, n = samples.shape
    matrices = np.broadcast_to(np.diag(np.ones(n-1), 1), (batch, n, n)).copy()
    i = np.arange(n)
    matrices[:, i, i] = samples
    return np.linalg.svd(matrices, compute_uv=False)[:, -1]


rng = np.random.default_rng(7051)
for n in range(2, 7):
    for rep in range(19):
        h = rng.uniform(0.9, 1.3, n-1)
        mu = rng.uniform(0.12, 0.72, n)*rng.choice([-1, 1], n)
        val = np.linalg.svd(matrix(mu, h), compute_uv=False)[-1]
        r = (np.maximum(abs(mu[:-1]), abs(mu[1:]))/h).max()
        p = np.prod(abs(mu))/np.prod(h)
        assert (1-r*r)*p <= val + 1e-14 and val <= p + 1e-14
        assert np.isclose(fock_gap(mu, h), np.sign(mu.prod())*val, atol=2e-13)
        mu[rep % n] = 0
        assert abs(fock_gap(mu, h)) < 2e-13
print('95 full even/odd Fock-space comparisons plus 95 one-zero tests passed')

# Average the independent uniform signs analytically; magnitudes from scrambled Sobol points.
for radius in [0.25, 0.5]:
    for n in [2, 3, 4]:
        times = []
        for seed in range(4):
            u = qmc.Sobol(2*n, scramble=True, rng=np.random.default_rng(seed)).random_base2(15)
            a, b = [gaps(x*radius) for x in np.hsplit(u, 2)]
            def contrast(t):
                return np.mean(np.exp(-0.5*(t*(a+b))**2) + np.exp(-0.5*(t*(a-b))**2))/2
            times.append(brentq(lambda t: contrast(t)-0.5, 0, (5/radius)**n))
        print(f'r={radius:.2f} n={n}: half-contrast hT/hbar {np.mean(times):.2f}, '
              f'scramble range [{min(times):.2f}, {max(times):.2f}]')
