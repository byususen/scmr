"""Quick checks (about a minute): numerical components, then a few published replications."""
import numpy as np
from scipy.linalg import solve as linsolve
from scipy.special import log_softmax
import studies
from model import *
from report import choose, compare

rng = np.random.default_rng(1)

# The change reported by a sweep equals the change of the full objective, and single moves are optimal.
for G in (2, 3, 8):
    n = 20*G; A = graph(rng.random((n, 2))); u = np.repeat(np.arange(G), 20).astype(np.int32)
    cc = rng.integers(2, 6, (n, 6)).astype(np.int32); ll = rng.normal(0, 3, (n, G)); phi = .7
    Q = lambda v: ll[np.arange(n), v].sum() + pseudo(A@np.eye(G)[v], v, phi)
    order = rng.permutation(n).astype(np.int32); brute = u.copy()
    for i in order:
        if (brute == brute[i]).sum() <= 8 or (cc[brute == brute[i]].sum(0) - cc[i]).min() < 3:
            continue
        v = np.repeat(brute[None], G, 0); v[:, i] = np.arange(G); q = np.array([Q(w) for w in v])
        if q.max() > q[brute[i]] + 1e-10:
            brute[i] = q.argmax()
    q0 = Q(u); gain = lib.sweep(G, n, 8, *ptr(u, order, A.indptr, A.indices, cc, ll), ct.c_double(phi))
    assert np.array_equal(u, brute) and abs(Q(u) - q0 - gain) < 1e-9
print('label sweep: ok')

# First-order conditions of the elastic net, computed independently of the solver.
x = np.asfortranarray(rng.normal(size=(900, 15))); y = rng.integers(1, 7, 900).astype(np.int32); kappa = 20.
b, _, _ = solve(x, y, np.ones(900, np.int32), 0, kappa)
p = np.exp(logprob(x, b)); g = np.c_[np.ones(900), x].T@(p - CLASSES[y - 1]); s = g[1:] + kappa*(1 - ALPHA)*b[1:]
kkt = np.where(b[1:] == 0, np.maximum(abs(s) - kappa*ALPHA, 0), abs(s + kappa*ALPHA*np.sign(b[1:])))
assert max(kkt.max(), abs(g[0]).max())/900 < 1e-4
print('coefficient solver: ok')

# Effective dimension against the trace with an explicit Hessian.
Z = np.c_[np.ones(900), x]; mask = b != 0; mask[0] = True; mask[0, -1] = False; i, j = np.where(mask); H = np.zeros((len(i),)*2)
for r in range(900):
    a = Z[r, i]; H += np.outer(a, a)*(np.diag(p[r]) - np.outer(p[r], p[r]))[np.ix_(j, j)]
D = np.diag((i != 0)*kappa*(1 - ALPHA))
assert abs(np.trace(linsolve(H + D, H)) - effective_dimension(Z, b, p, kappa)) < 1e-8
print('effective dimension: ok')

c = studies.generate(studies.source('pilot', 1), 'T04M0')['site'][:80].reshape(-1, 2)
assert np.array_equal(np.diff(graph(c).indptr), np.diff(studies.rewire(c).indptr))
print('degree-preserving rewiring: ok')

values = [f'{u}_{m}' for u in ('block', 'site') for m in ('loss', 'kappa', 'brier', 'ari')]
n, d = compare([a for case, r in (('T04M0', 1), ('T04M3', 7), ('T12M2', 500)) for a in studies.prediction(case, r)], 'prediction', ('case', 'rep'), values)
print(f'prediction study: {n} published replications, largest difference {d:.1e}'); assert n == 3 and d < 1e-6
n, d = compare(choose([a for case, r in (('T04NULL', 2), ('T04M0', 3)) for a in studies.selection(case, r)]), 'selection', ('case', 'rep', 'search', 'criterion'), ('G', 'loss', 'ari'))
print(f'selection study: {n} published choices, largest difference {d:.1e}'); assert n == 8 and d < 1e-6
n, d = compare(studies.graph_pilot('T04M2', 2), 'graph', ('case', 'rep'), ('block_loss', 'original_loss', 'rewired_loss', 'rewired_distinct_loss'))
print(f'graph pilot: {n} replication, largest difference {d:.1e}'); assert n == 1 and d < 1e-6
print('All checks passed')
