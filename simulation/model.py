"""Estimation, tuning and prediction (Sections 3 and 4 of the article)."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import ctypes as ct
import numpy as np
from pathlib import Path
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
from scipy.special import log_softmax, softmax
from sklearn.cluster import KMeans

ALPHA, TOL, CLASSES = .5, 3.5e-5, np.eye(6)
_path = Path(__file__).resolve().parent/('solver.dll' if os.name == 'nt' else 'solver.so')
if not _path.exists():
    raise SystemExit('Run "python build.py" first.')
lib = ct.CDLL(str(_path))
lib.fit_regime.restype = None
lib.sweep.restype = ct.c_double


def ptr(*arr):
    return [ct.c_void_p(x.ctypes.data) for x in arr]


def solve(X, Y, labels, j, kappa, prior=None):
    """Penalised regression for the records with label j + 1."""
    out = np.zeros(102)
    opts = np.array([kappa, ALPHA, prior is not None, TOL, 9216])
    dims = np.array([len(Y), 15, j + 1], np.int32)
    prior = np.zeros((16, 6)) if prior is None else prior
    assert X.flags.f_contiguous and Y.dtype == labels.dtype == np.int32
    lib.fit_regime(*ptr(X, Y, labels, dims, opts, prior, out))
    if not (out[-6] == 1 and out[-2] <= TOL and np.isfinite(out).all() and out[-4] - out[-3] >= out[-1] - 1e-8):
        raise ValueError('no convergence')
    return out[:96].reshape(16, 6), out[-3], out[-2]


def logprob(x, b):
    return log_softmax(x@b[1:] + b[0], axis=1)


def log_loss(y, l):
    return -l[np.arange(len(y)), y - 1].mean()


def metrics(y, l):
    tab = np.bincount((y - 1)*6 + l.argmax(1), minlength=36).reshape(6, 6)/len(y)
    e = tab.sum(1)@tab.sum(0)
    return dict(loss=log_loss(y, l), kappa=(np.trace(tab) - e)/(1 - e),
                brier=np.square(np.exp(l) - CLASSES[y - 1]).sum(1).mean())


def scale(x, v):
    mu, sd = x.mean(0), x.std(0)
    return np.asfortranarray((x - mu)/sd), (v - mu)/sd


def nearest(x, v):
    return np.argsort(cdist(v, x), axis=1, kind='stable')[:, :8]


def symmetric(nb, n):
    M = np.zeros((n, n)); M[np.arange(n)[:, None], nb] = 1
    return csr_matrix(np.maximum(M, M.T))


def graph(x):
    D = cdist(x, x); np.fill_diagonal(D, np.inf)
    return symmetric(np.argsort(D, axis=1, kind='stable')[:, :8], len(x))


def pseudo(S, u, phi):
    return log_softmax(S*phi, axis=1)[np.arange(len(u)), u].sum()


def interaction(A, u):
    """Maximum pseudo-likelihood estimate on [0, 20] and the attained value."""
    S = A@np.eye(u.max() + 1)[u]
    d = S.max(1)[:, None] - S; gap = d[np.arange(len(u)), u].sum()
    score = lambda p: (softmax(-d*p, axis=1)*d).sum() - gap
    p = 0. if score(0) <= 0 else (20. if score(20) >= 0 else brentq(score, 0, 20))
    return p, pseudo(S, u, p)


def class_counts(y, n):
    return CLASSES[y - 1].reshape(n, -1, 6).sum(1).astype(np.int32)


def feasible(u, cc, lo, g):
    return np.bincount(u, minlength=g).min() >= lo and (np.eye(g)[u].T@cc).min() >= 3


def kmeans_start(data, cc, lo, g, seed):
    for j in range(24):
        u = KMeans(g, n_init=1, random_state=seed + j).fit_predict(data).astype(np.int32)
        if feasible(u, cc, lo, g):
            return u
    return None


def profiles(Z, Y, c):
    """Local ridge coefficients of every node for start S2."""
    n = len(c); L = len(Y)//n
    nn = np.argsort(cdist(c, c), axis=1, kind='stable')[:, :max(4, round(108/L))]
    D = Z.reshape(n, L, 16); H = (CLASSES[Y - 1] - 1/6).reshape(n, L, 6)
    xx = (D.transpose(0, 2, 1)@D)[nn].sum(1); xy = (D.transpose(0, 2, 1)@H)[nn].sum(1)
    return np.linalg.solve(xx + np.eye(16)*5, xy).reshape(n, -1)


def fit(X, Y, A, u, cc, lo, kappa, seed):
    """Algorithm 1 from the labels u. Returns information, labels and coefficients."""
    G = int(u.max()) + 1; J = np.eye(G); n = len(u); L = len(Y)//n
    B = [None]*G; pen = np.zeros(G); ll = np.zeros((n, G)); q = -np.inf; kkt = 0
    change = range(G); p, sp = interaction(A, u)
    for it in range(1, 51):
        g = (u + 1).repeat(L)
        for j in change:
            B[j], pen[j], k = solve(X, Y, g, j, kappa, B[j]); kkt = max(k, kkt)
            ll[:, j] = logprob(X, B[j])[np.arange(len(Y)), Y - 1].reshape(n, L).sum(1)
        Q = lambda: ll[np.arange(n), u].sum() - sum(pen) + sp
        q0 = Q(); assert q0 >= q - 1e-6
        old = u.copy(); order = np.random.default_rng(seed + it).permutation(n).astype(np.int32)
        gain = lib.sweep(G, n, lo, *ptr(u, order, A.indptr, A.indices, cc, ll), ct.c_double(p))
        sp = pseudo(A@J[u], u, p); q1 = Q()
        p, sp = interaction(A, u); q = Q()
        assert abs(q1 - q0 - gain) < 1e-6 and q >= q1 - 1e-6 and feasible(u, cc, lo, G)
        if np.array_equal(old, u):
            return dict(q=q, phi=p, iterations=it, kkt=kkt), u, B
        change = np.unique(np.r_[old[old != u], u[old != u]])
    raise ValueError('no move-free sweep')


def predict(V, nb, f):
    """Log probabilities for new records. nb holds the training neighbours of every new node."""
    info, u, B = f
    w = log_softmax(np.eye(len(B))[u[nb]].sum(1)*info['phi'], axis=1).repeat(len(V)//len(nb), axis=0)
    return np.logaddexp.reduce([logprob(V, b) + w[:, j, None] for j, b in enumerate(B)])


def tune(x, y, xy, fold, seed):
    """Penalty of Section 4.4: pooled one-standard-error value times a multiplier. Also the Global-EN penalty."""
    grid = np.array([.032, .016, .008, .004, .002, .001, .0005]); mult = np.array([1/16, .25, 1, 4]); cache = {}

    def path(a):
        key = tuple(sorted(a))
        if key not in cache:
            ix = np.isin(fold, a); X, V = scale(x[~ix], x[ix]); Y = y[~ix].ravel(); U = np.ones_like(Y); b = None; loss = []
            for lam in grid:
                b, _, _ = solve(X, Y, U, 0, lam*len(Y), b)
                loss.append(-logprob(V, b)[np.arange(len(V)), y[ix] - 1])
            cache[key] = {i: np.mean(np.array(loss)[:, fold[ix] == i], 1) for i in a}
        return cache[key]

    def choose(a):
        l = np.array([path(a + [i])[i] for i in range(1, 6) if i not in a]); m = l.mean(0); j = m.argmin()
        return grid[j], grid[m <= m[j] + l[:, j].std(ddof=1)/np.sqrt(len(l))][0]

    base, one = choose([]); values = []
    for i in range(1, 6):
        a = fold != i; X, V = scale(x[a], x[~a]); Y = y[a]; c = xy[a.reshape(80, -1)[:, 0]]
        u = kmeans_start(c, class_counts(Y, 64), 8, 3, seed + 100*i)
        if u is None:
            raise ValueError('no feasible tuning partition')
        phi = interaction(graph(c), u)[0]; nb = nearest(c, xy[~a.reshape(80, -1)[:, 0]])
        g = (u + 1).repeat(len(Y)//64); w = choose([i])[1]; row = []
        for m in mult:
            try:
                B = [solve(X, Y, g, j, w*m*len(Y)/3)[0] for j in range(3)]
                row.append(log_loss(y[~a], predict(V, nb, (dict(phi=phi), u, B))))
            except ValueError:
                row.append(np.inf)
        values.append(row)
    val = np.mean(values, 0)
    if not np.isfinite(val.min()):
        raise ValueError('tuning failed')
    return base, one, mult[np.where(val == val.min())[0][-1]]


def effective_dimension(x, b, p, kappa):
    """Equation (4.4) for one regime; the redundant intercept is dropped."""
    mask = b != 0; mask[0] = True; mask[0, -1] = False
    i, j = np.where(mask); Z = x[:, i]; P = p[:, j]; H = -(Z*P).T@(Z*P)
    for k in range(6):
        a = np.where(j == k)[0]; W = Z[:, a]
        H[np.ix_(a, a)] += W.T@(W*p[:, k, None])
    return eigvalsh(H, H + np.diag((i != 0)*kappa*(1 - ALPHA))).sum()
