"""Summarise results.  python report.py [folder]

Reads <folder>/{prediction,selection,graph}.jsonl from run.py. Without a folder it reads the
results used in the article from reference/. Prints the planned contrasts, Table S1, Table 2,
Table S2 and the graph pilot. Simulations run again are also compared with reference/.
"""
import csv, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import binomtest, t

here = Path(__file__).resolve().parent


def number(v):
    try:
        return float(v)
    except ValueError:
        return v


def reference(name):
    with (here/'reference'/f'{name}.csv').open(newline='') as f:
        return [{k: number(v) for k, v in row.items()} for row in csv.DictReader(f)]


def choose(rows):
    """Regime count with the smallest criterion for every replication and search."""
    groups = defaultdict(list); out = []
    for a in rows:
        if 'bic' in a:
            groups[a['case'], a['rep'], a['search']].append(a)
    for (case, rep, search), g in sorted(groups.items()):
        for ic in ('aic', 'bic'):
            b = min(g, key=lambda a: a[ic])
            out.append(dict(case=case, rep=rep, search=search, criterion=ic, G=b['G'], loss=b['loss'], ari=b['ari']))
    return out


def load(folder, name):
    if folder is None:
        return reference(name)
    path = Path(folder)/f'{name}.jsonl'
    rows = [a for line in path.open() for a in json.loads(line)['rows']] if path.exists() else []
    return choose(rows) if name == 'selection' else rows


def interval(v):
    v = np.asarray(v); se = v.std(ddof=1)/np.sqrt(len(v)) if len(v) > 1 else np.nan
    w = se*t.ppf(.975, len(v) - 1) if len(v) > 1 else np.nan
    return v.mean(), se, v.mean() - w, v.mean() + w


def compare(rows, name, keys, values):
    old = {tuple(a[k] for k in keys): a for a in reference(name)}; n = 0; worst = 0
    for a in rows:
        b = old.get(tuple(a[k] for k in keys))
        if b:
            n += 1; worst = max([worst] + [abs(a[v] - b[v]) if v in a else np.inf for v in values])
    return n, worst


def main(folder):
    rows = load(folder, 'prediction'); d = defaultdict(dict); k = defaultdict(list); b = defaultdict(list)
    for a in rows:
        if 'block_loss' in a and 'site_loss' in a:
            d[a['case']][a['rep']] = a['site_loss'] - a['block_loss']
            k[a['case']].append(a['block_kappa'] - a['site_kappa']); b[a['case']].append(a['site_brier'] - a['block_brier'])
    if d:
        print('Site minus block log loss D (Section 6.2, Table S1)\n  case    n     mean     mcse      low     high  median  wins    kappa    brier')
    for c, v in sorted(d.items()):
        x = np.array(list(v.values()))
        print(f'  {c} {len(x):4d}' + ''.join(f' {q:8.5f}' for q in interval(x)) + f' {np.median(x):7.4f} {np.mean(x > 0):5.1%} {np.mean(k[c]):8.5f} {np.mean(b[c]):8.5f}')
    for x, y in (('T12M0', 'T04M0'), ('T12M2', 'T12M0')):
        r = sorted(d[x].keys() & d[y].keys())
        if r:
            print(f'  {x} - {y}' + ''.join(f' {q:8.5f}' for q in interval([d[x][i] - d[y][i] for i in r])))
    if folder and rows:
        print('  compared with reference: %d data sets, largest difference %.1e' % compare(rows, 'prediction', ('case', 'rep'),
              [f'{u}_{m}' for u in ('block', 'site') for m in ('loss', 'kappa', 'brier', 'ari')]))

    picks = load(folder, 'selection'); table = defaultdict(dict)
    for a in picks:
        table[a['case'], a['criterion'], a['search']][a['rep']] = a
    if picks:
        print('\nNumber of regimes (Section 6.4, Table 2)\n  case    criterion search     n  under correct  over   rate  interval        mean ARI')
    for (c, ic, s), v in sorted(table.items(), key=lambda q: (q[0][2] != 'three', q[0])):
        true = 1 if 'NULL' in c else 3; g = np.array([a['G'] for a in v.values()]); hit = int((g == true).sum())
        ci = binomtest(hit, len(g)).proportion_ci(method='wilson')
        print(f'  {c:8}{ic:10}{s:9}{len(g):4d} {(g < true).sum():5d} {hit:6d} {(g > true).sum():6d} {hit/len(g):7.2%}  {ci.low:.3f}-{ci.high:.3f} {np.mean([a["ari"] for a in v.values()]):10.3f}')
    if picks:
        print('\nEffect of the split-merge path on the same replications (Table S2)\n  case    criterion corrected displaced changed')
    for c, ic, s in sorted(table):
        if s == 'three':
            true = 1 if 'NULL' in c else 3; x, y = table[c, ic, 'three'], table[c, ic, 'extended']; r = x.keys() & y.keys()
            print(f'  {c:8}{ic:10}{sum(x[i]["G"] != true == y[i]["G"] for i in r):8d} {sum(x[i]["G"] == true != y[i]["G"] for i in r):9d} {sum(x[i]["G"] != y[i]["G"] for i in r):7d}')
    if folder and picks:
        print('  compared with reference: %d choices, largest difference %.1e' % compare(picks, 'selection', ('case', 'rep', 'search', 'criterion'), ('G', 'loss', 'ari')))

    g = load(folder, 'graph'); by = defaultdict(list)
    for a in g:
        by[a['case']].append(a)
    names = ('original', 'original_distinct', 'rewired', 'rewired_distinct')
    if g:
        print('\nGraph pilot: site minus block log loss (Section 6.3)\n  case    n' + ''.join(f'{x:>19}' for x in names) + '  at bound (original, rewired)')
    for c, v in sorted(by.items()):
        cols = [interval([a[x + '_loss'] - a['block_loss'] for a in v]) for x in names]
        cap = [sum(a[x + '_phi'] > 19.999999 for a in v) for x in ('original', 'rewired')]
        print(f'  {c} {len(v):3d}' + ''.join(f'   {q[0]:7.4f} ({q[1]:.4f})' for q in cols) + f'  {cap[0]}, {cap[1]}')
    if g:
        m = lambda x: np.mean([a[x] for a in g])
        print(f'  within-block edges {m("original_within"):.2%} and {m("rewired_within"):.2%}; mean edge length {m("original_edge_length"):.4f} and {m("rewired_edge_length"):.4f}')
    if folder and g:
        print('  compared with reference: %d data sets, largest difference %.1e' % compare(g, 'graph', ('case', 'rep'), ['block_loss'] + [x + '_loss' for x in names]))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
