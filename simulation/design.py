"""Simulated survey panels: 100 blocks of nine sites, 15 predictors, six classes, three regimes."""
import numpy as np
from itertools import product
from scipy.special import softmax

PHASE = {'pilot': 212, 'confirm': 213}
GRID = np.array(list(product([-1, 0, 1], repeat=2)))
L = np.linalg.cholesky(.5**np.abs(np.subtract.outer(np.arange(15), np.arange(15))))
# visits, minority sites per block, strength of the regime differences
CASES = {f'T{t:02d}M{m}': dict(T=t, m=m, delta=.5, null=False) for t in (4, 12) for m in range(5)}
CASES.update({f'T{t:02d}NULL': dict(T=t, m=0, delta=0., null=True) for t in (4, 12)})


def source(phase, r):
    """Random draws of replication r, shared by all conditions. Every component has its own stream."""
    R = lambda j: np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261229, PHASE[phase], r, j])))
    q = R(1); centres = []
    while len(centres) < 100:
        u = q.uniform([-1, 0], [1, 2], (160, 2))
        centres.extend(u[u[:, 0]**2 + .5*u[:, 1]**2 >= .25])
    xy = np.asarray(centres[:100])
    primary = (np.floor((xy[:, 0] + 1)*1.5) + np.floor(xy[:, 1]*1.5)).astype(int) % 3
    alt = (primary + R(2).integers(1, 3, 100)) % 3
    rank = R(3).random((100, 9)).argsort(axis=1).argsort(axis=1)
    x = R(7).normal(size=(100, 9, 12, 15))@L.T
    base = R(8).normal(0, .6, (5, 6))
    dev = R(9).normal(size=(3, 5, 6))
    intercept = R(10).normal(0, .5, (3, 6))
    U = R(11).random((100, 9, 12))
    folds = np.r_[R(12).permutation(np.repeat(np.arange(1, 6), 16)), np.zeros(20, int)]
    return dict(xy=xy, primary=primary, alt=alt, rank=rank, x=x, base=base, dev=dev, intercept=intercept, U=U, folds=folds)


def generate(a, case):
    """Data of one condition. The first 80 blocks are for training and the last 20 are held out."""
    c = CASES[case]; T = c['T']; d = c['delta']
    g = np.where(a['rank'] < c['m'], a['alt'][:, None], a['primary'][:, None])
    if c['null']:
        g[:] = 0
    x = a['x'][:, :, :T]
    B = a['base'] + d*a['dev']; B -= B.mean(-1, keepdims=True)
    b = d*a['intercept']; b -= b.mean(-1, keepdims=True)
    eta = np.einsum('bstp,bspc->bstc', x[..., :5], B[g]) + b[g][:, :, None, :]
    P = softmax(eta, axis=-1)
    y = 1 + (a['U'][:, :, :T, None] > P.cumsum(-1)[..., :-1]).sum(-1)
    return dict(x=x, y=y, centres=a['xy'], site=a['xy'][:, None, :] + .02*GRID, fold=a['folds'], g=g)
