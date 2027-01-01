"""The three studies: prediction (Section 6.2), graph pilot (6.3) and regime selection (6.4)."""
import itertools
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import triu
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from design import source, generate, CASES
from model import *


class Data:
    """One simulated data set with its tuned penalties."""
    def __init__(self, phase, case, r):
        z = self.z = generate(source(phase, r), case)
        self.seed = (100000000 if phase == 'confirm' else 100000) + 10000*r
        x = z['x'].reshape(-1, 15); y = z['y'].ravel().astype(np.int32); N = self.N = len(y)*4//5
        self.Y, self.ytest = y[:N], y[N:]
        self.X, self.V = scale(x[:N], x[N:]); self.Z = np.c_[np.ones(N), self.X]
        self.base, self.one, self.mult = tune(x[:N], self.Y, z['centres'][:80], z['fold'][:80].repeat(9*CASES[case]['T']), self.seed)
        self.total = N*self.one*self.mult
        self.blocks = z['centres']; self.sites = z['site'].reshape(-1, 2)

    def nodes(self, unit):
        c = self.blocks if unit == 'block' else self.sites; n = len(c)*4//5
        return c[:n], c[n:], n//10, class_counts(self.Y, n)


def best(fits):
    return max([f for f in fits if f is not None], key=lambda f: f[0]['q'], default=None)


def three_starts(d, unit, A=None):
    c, new, lo, cc = d.nodes(unit); A = graph(c) if A is None else A; fits = []; notes = []
    for s, data in enumerate([c, profiles(d.Z, d.Y, c), c], 1):
        u = kmeans_start(data, cc, lo, 3, d.seed + 1000*s)
        try:
            if u is None:
                raise ValueError('no feasible start')
            f = fit(d.X, d.Y, A, u, cc, lo, d.total/3, d.seed + 5000); f[0]['start'] = s; fits.append(f)
        except ValueError as e:
            notes.append(f'{unit} S{s}: {e}')
    return best(fits), notes


def prediction(case, r, phase='confirm'):
    """Block and site labels at three regimes on the same held-out blocks."""
    d = Data(phase, case, r); out = dict(case=case, rep=r)
    for unit in ('block', 'site'):
        f, notes = three_starts(d, unit); out[unit + '_notes'] = '; '.join(notes)
        if f is None:
            continue
        c, new, _, _ = d.nodes(unit)
        m = metrics(d.ytest, predict(d.V, nearest(c, new), f))
        truth = d.z['g'][:80].ravel(); labels = f[1].repeat(720//len(c))
        out.update({f'{unit}_{k}': v for k, v in dict(**m, phi=f[0]['phi'], start=f[0]['start'], kkt=f[0]['kkt'],
                                                     ari=adjusted_rand_score(truth, labels)).items()})
    return [out]


def distinct(c, v):
    """Nearest site in each of the eight nearest blocks."""
    D = cdist(v, c).reshape(len(v), 80, 9); b = np.argsort(D.min(2), axis=1, kind='stable')[:, :8]
    return 9*b + np.take_along_axis(D.argmin(2), b, 1)


def rewire(c):
    """Swap edges inside blocks for edges between blocks. Every site keeps its degree."""
    A = graph(c); M = A.toarray(); arr = np.stack(triu(A).nonzero(), axis=1); arr = arr[arr[:, 0]//9 == arr[:, 1]//9]
    d = cdist(c, c); e0, e1 = arr[:, 0], arr[:, 1]
    cost = d[np.ix_(e0, e0)] + d[np.ix_(e1, e1)]; reverse = d[np.ix_(e0, e1)] + d[np.ix_(e1, e0)]
    used = np.zeros(len(arr), bool)
    for i, (a, b) in enumerate(arr):
        if used[i]:
            continue
        ok = ~used & (e0//9 != a//9)
        q = np.where(ok & (M[a, e0] == 0) & (M[b, e1] == 0), cost[i], np.inf)
        v = np.where(ok & (M[a, e1] == 0) & (M[b, e0] == 0), reverse[i], np.inf)
        if not np.isfinite(min(q.min(), v.min())):
            continue
        if q.min() <= v.min():
            j = q.argmin(); x, y = arr[j]
        else:
            j = v.argmin(); y, x = arr[j]
        used[i] = used[j] = True
        M[a, b] = M[b, a] = M[x, y] = M[y, x] = 0
        M[a, x] = M[x, a] = M[b, y] = M[y, b] = 1
    B = csr_matrix(M)
    assert (B != B.T).nnz == 0 and np.array_equal(A.indptr, B.indptr)
    return B


def graph_pilot(case, r):
    """Site labels on the original and on a rewired graph, with ordinary or distinct-block prediction neighbours."""
    d = Data('pilot', case, r); c, new, _, _ = d.nodes('site'); cb, nb, _, _ = d.nodes('block'); out = dict(case=case, rep=r)
    score = lambda f, k: log_loss(d.ytest, predict(d.V, k, f))
    out['block_loss'] = score(three_starts(d, 'block')[0], nearest(cb, nb))
    for name, A in (('original', graph(c)), ('rewired', rewire(c))):
        f, _ = three_starts(d, 'site', A); i, j = A.nonzero()
        out.update({name + '_loss': score(f, nearest(c, new)), name + '_distinct_loss': score(f, distinct(c, new)),
                    name + '_phi': f[0]['phi'], name + '_within': np.mean(i//9 == j//9),
                    name + '_edge_length': np.linalg.norm(c[i] - c[j], axis=1).mean()})
    return [out]


def selection(case, r, K=8):
    """Block models with one to eight regimes: three starts, and the same plus the split-merge path S5."""
    d = Data('confirm', case, r); X, Y, Z, N, seed = d.X, d.Y, d.Z, d.N, d.seed
    c, new, lo, cc = d.nodes('block'); n = len(c); L = N//n; A = graph(c); nb = nearest(c, new)

    def candidate(u, g):
        if u is None or not feasible(u, cc, lo, g):
            return None
        try:
            return fit(X, Y, A, u.copy(), cc, lo, d.total/g, seed + 5000)
        except ValueError:
            return None

    def splits(f, g):
        _, u, B = f; proposals = []
        for j, b in enumerate(B):
            ix = np.where(u == j)[0]
            if len(ix) < lo*2:
                continue
            m = (u == j).repeat(L); R = CLASSES[Y[m] - 1] - np.exp(logprob(X[m], b))
            S = np.einsum('bti,btj->bij', Z[m].reshape(-1, L, 16), R.reshape(-1, L, 6)).reshape(len(ix), -1)
            S -= S.mean(0); pcs = S@np.linalg.eigh(S.T@S)[1][:, -5:]
            W = A[ix][:, ix]; smooth = (pcs + W@pcs)/(1 + np.asarray(W.sum(1)).reshape(-1, 1))
            labels = KMeans(2, n_init=5, random_state=seed + 100*g + j).fit_predict(smooth)
            new_u = u.copy(); new_u[ix[labels == 1]] = g - 1
            if feasible(new_u, cc, lo, g):
                proposals.append((sum((smooth[labels == l].mean(0)**2).sum()*sum(labels == l) for l in range(2)), new_u))
        return [u for _, u in sorted(proposals, key=lambda p: -p[0])[:3]]

    path = {1: candidate(np.zeros(n, np.int32), 1)}
    for g in range(2, K + 1):
        f = best([candidate(u, g) for u in splits(path[g - 1], g)])
        if f is None:
            break
        path[g] = f
    for g in range(max(path), 2, -1):
        _, u, B = path[g]; v = u.repeat(L); ll = np.stack([logprob(X, b)[np.arange(N), Y - 1] for b in B], 1)
        cross = lambda i, j: (ll[v == i, i] - ll[v == i, j]).mean()
        merges = sorted((cross(i, j) + cross(j, i), i, j) for i, j in itertools.combinations(range(g), 2)); pool = [path[g - 1]]
        for _, i, j in merges[:3]:
            w = u.copy(); w[w == j] = i; w[w > j] -= 1; pool.append(candidate(w, g - 1))
        path[g - 1] = best(pool)

    def evaluate(f):
        info, u, B = f; g = len(B); df = float(g > 1); ll = 0
        for j, b in enumerate(B):
            m = (u == j).repeat(L); l = logprob(X[m], b)
            df += effective_dimension(Z[m], b, np.exp(l), d.total/g); ll += l[np.arange(sum(m)), Y[m] - 1].sum()
        dev = -2*(ll + pseudo(A@np.eye(g)[u], u, info['phi']))
        return dict(loss=log_loss(d.ytest, predict(d.V, nb, f)), q=info['q'], df=df, aic=dev + 2*df, bic=dev + np.log(N)*df,
                    ari=adjusted_rand_score(d.z['g'][:80, 0], u))

    coef = profiles(Z, Y, c); rows = []
    for g in range(1, K + 1):
        three = path[1] if g == 1 else best([candidate(kmeans_start(x, cc, lo, g, seed + 1000*s), g) for s, x in enumerate([c, coef, c], 1)])
        fallback = 0
        if three is None:  # balanced assignment to k-means centres
            size = np.full(g, n//g); size[:n % g] += 1; slots = np.repeat(np.arange(g), size)
            for fallback in range(1, 25):
                centres = KMeans(g, n_init=1, random_state=seed + 7000 + 30*g + fallback - 1).fit(c).cluster_centers_
                a, b = linear_sum_assignment(cdist(c, centres[slots], metric='sqeuclidean'))
                u = np.empty(n, dtype=np.int32); u[a] = slots[b]; three = candidate(u, g)
                if three is not None:
                    break
        for search, f in (('three', three), ('extended', best([three, path.get(g)]))):
            rows.append(dict(case=case, rep=r, search=search, G=g, fallback=int(fallback > 0), **(evaluate(f) if f else {})))
    return rows
