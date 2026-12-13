"""Direct hopping between the adjacent ends of two matched Kitaev chains.

Independent tests: occupation-basis many-body Hamiltonian, compression of
the tunnel term, and full Majorana singular values. Energies have hbar=1.
"""
import itertools
import numpy as np


def chain(mu, links):
    m = np.diag(mu) + np.diag(links, 1)
    s = np.linalg.svd(m, compute_uv=False)
    return m, np.sign(np.prod(mu))*s[-1], s


def low_amplitudes(matrix, index):
    a, _, bt = np.linalg.svd(matrix)
    # Orient the lowest pair so its signed energy is odd minus even.
    return a[index,-1], np.sign(np.prod(np.diag(matrix)))*bt[-1,index]


def occupation(mu, links, left_n, q):
    # Within either chain, M[i,i+1]=h gives +h/2 hopping, -h/2 pair creation.
    # On the junction only the number-conserving hopping acts.
    states = [k for k in range(1 << len(mu)) if (-1)**k.bit_count() == q]
    pos = {k: i for i, k in enumerate(states)}
    h0 = np.zeros((len(states), len(states)))
    link = np.zeros_like(h0)
    for i, k in enumerate(states):
        h0[i, i] = sum(x*(((k >> j) & 1)-.5) for j, x in enumerate(mu))
        for j, h in enumerate(links):
            other = pos[k ^ (3 << j)]
            different = ((k >> j) & 3) in (1, 2)
            if j == left_n-1:
                link[i, other] = int(different)
            else:
                h0[i, other] = (.5 if different else -.5)*h
    return h0, link


def experiment(left, right, tau, inner=True, sites=None):
    ml, hl = left
    mr, hr = right
    cut = len(ml)
    # Zero-based site indices. Defaults are the adjacent junction pair
    # or the opposite, outermost ends of the two chains.
    a,b = sites if sites else ((cut-1,0) if inner else (0,len(mr)-1))
    assert (a == cut-1) == (b == 0) == inner
    mat_l, el, sl = chain(ml, hl)
    mat_r, er, sr = chain(mr, hr)
    al,bl = low_amplitudes(mat_l,-1)
    ar,br = low_amplitudes(mat_r,0)
    X,Y = al*br,ar*bl
    beta = min(sl[-2], sr[-2])
    gap = beta - abs(el) - abs(er)
    assert gap > 2*abs(tau)
    gamma = beta-max(abs(el),abs(er))-2*abs(tau)
    log_limit = 2*tau**2/((beta-abs(tau))*gamma)
    delta = tau**2/(gap-2*abs(tau))
    limit = delta*(2*np.hypot(abs(el)+abs(er),2*tau)+delta)
    target = 2*el*er
    alpha = tau**2/(ml[-1]*mr[0])
    bulk = np.prod(sl[:-1])*np.prod(sr[:-1])
    contrast = np.zeros(2)
    projected = np.zeros(2)
    predicted = np.zeros(2)
    transverse = []
    worst = 0.
    for u,v in itertools.product((-1,1), repeat=2):
        l,r = ml.copy(),mr.copy()
        l[a] *= u
        r[b] *= v
        mat = np.zeros((len(l)+len(r),)*2)
        mat[:cut,:cut] = chain(l,hl)[0]
        mat[cut:,cut:] = chain(r,hr)[0]
        mat[cut-1,cut] = mat[cut,cut-1] = tau
        s = np.linalg.svd(mat, compute_uv=False)[::-1]
        R = bulk/np.prod(s[2:])
        assert abs(np.log(R)) <= log_limit + 1e-12
        z = (u*v-alpha) if inner else u*v*(1-alpha)
        signed = el*er*z*R
        assert abs(signed-np.linalg.det(mat)/np.prod(s[2:])) < 2e-13
        t2 = []
        for j,q in enumerate((1,-1)):
            h0, link = occupation(np.r_[l,r], np.r_[hl,0.,hr], cut, q)
            exact = np.linalg.eigvalsh(h0+tau*link)[:2]
            eig, vec = np.linalg.eigh(h0)
            P = vec[:, :2]
            small = np.diag(eig[:2]) + tau*P.T@link@P
            reduced = np.linalg.eigvalsh(small)
            assert np.all(reduced-exact >= -2e-12)
            assert np.all(reduced-exact <= delta+2e-12)
            g2 = (exact[1]-exact[0])**2
            g2p = (reduced[1]-reduced[0])**2
            theory = s[0]**2+s[1]**2+2*q*signed
            worst = max(worst, abs(g2-theory))
            t2.append(g2p-(u*el+q*v*er)**2)
            sign = 1 if inner else u*v
            assert abs(t2[-1]-tau**2*(X-q*sign*Y)**2) < 2e-12
            contrast[j] += u*v*g2/4
            projected[j] += u*v*g2p/4
            predicted[j] += u*v*theory/4
        transverse.append(t2)
    assert worst < 2e-12
    assert np.max(abs(contrast-predicted)) < 2e-12
    assert np.max(abs(contrast-projected)) <= limit+2e-12
    if inner:
        assert np.max(np.ptp(transverse,axis=0)) < 2e-12
        assert np.max(abs(projected-[target,-target])) < 2e-12
        paired = (contrast[0]-contrast[1])/2
        rel = max(1.,abs(alpha))*np.expm1(log_limit)
        assert abs(paired-target) <= abs(target)*rel+2e-12
    else:
        assert abs(projected[0]-target+2*tau**2*X*Y) < 2e-12
        assert abs(contrast.sum()) < 2e-12
        assert abs(contrast[0]-target*(1-alpha)*R) < 2e-12
    return contrast, projected, target, limit, log_limit, worst


def main():
    rng = np.random.default_rng(1057)
    count = 0
    worst = 0.
    def random_chain(n):
        return (rng.uniform(.09,.32,n)*rng.choice([-1.,1.],n),
                rng.uniform(.9,1.3,n-1))
    for nl,nr in [(2,2),(2,3),(3,3),(3,4),(4,4)]:
        for tau in (0., .003, -.02, .07):
            left,right = random_chain(nl),random_chain(nr)
            for inn in (True,False):
                sites = None if inn else (int(rng.integers(nl-1)),int(rng.integers(1,nr)))
                *_, err = experiment(left,right,tau,inn,sites)
                worst = max(worst,err)
                count += 8
    print(f"{count} occupation-block checks, lengths 2-4, both parities, signed onsite and unequal links.")
    print(f"Maximum squared-gap discrepancy vs full Majorana identity: {worst:.3e}.")
    print("Fixed-parity absolute and two-parity relative bounds passed.")
    chain2 = (np.array([.22,.04]),np.ones(1))
    mirror = (chain2[0][::-1].copy(),np.ones(1))
    for tau in (0.,.002,.04,.06):
        for inner in (True,False):
            c,p,t,b,log_limit,_ = experiment(chain2,mirror,tau,inner)
            print(f"tau={tau:.3f} {('inner' if inner else 'outer'):5s} target={t:.9e} "
                  f"C+={c[0]:.9e} C-={c[1]:.9e} paired={(c[0]-c[1])/2:.9e} "
                  f"projected_C+={p[0]:.9e} projection_error_bound={b:.9e}")
            if inner:
                print(f"Paired relative error bound: "
                      f"{max(1., (tau/.04)**2)*np.expm1(log_limit):.9e}")
            if not inner and tau==.04:
                assert np.max(abs(c)) < 2e-13 and t > 1e-4
            if not inner and tau==.06:
                assert c[0] < 0 < c[1]


if __name__ == "__main__":
    main()
