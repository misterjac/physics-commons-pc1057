"""Small exact checks for the inverse, the length-uniform bound and the four-setting test."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random


def verify_chain(mu, h):
    n = len(mu)
    p = prod(map(abs, mu)) / prod(h)
    r = max(max(abs(mu[j]), abs(mu[j+1])) / h[j] for j in range(n-1))
    inverse = [[Q(0) if j < i else (-1)**(j-i)*prod(h[i:j])/prod(mu[i:j+1])
                for j in range(n)] for i in range(n)]
    for i, j in product(range(n), repeat=2):
        value = mu[i]*inverse[i][j]
        if i < n-1:
            value += h[i]*inverse[i+1][j]
        assert value == int(i == j)
        if i <= j:
            assert abs(p*inverse[i][j]) <= r**(i+n-1-j)
    assert abs(inverse[0][-1])*p == 1
    assert sum((p*x)**2 for row in inverse for x in row) <= 1 / (1-r*r)**2


rng = Random(1057)
count = 0
for n in range(2, 10):
    for sample in range(18):
        h = [Q(rng.randint(9, 18), 4) for _ in range(n-1)]
        mu = [Q(rng.choice([-1, 1]) * rng.randint(1, 8), 4) for _ in range(n)]
        verify_chain(mu, h)
        count += 1
print(f'{count} rational inhomogeneous chains of lengths 2 through 9 verified')

for a, b, delta, transverse, parity in product([Q(-2, 7), Q(3, 5)], [Q(-5, 8), Q(1, 3)],
                                                [Q(0), Q(7, 9)], [Q(0), Q(9, 4)], [-1, 1]):
    signal = sum(s*t*(transverse**2 + (delta+s*a+parity*t*b)**2)
                 for s, t in product([-1, 1], repeat=2)) / 4
    assert signal == 2*parity*a*b
print('32 rational four-setting contrasts verified for both parity sectors')
