"""Run a study.  python run.py {prediction|selection|graph} [--reps 1-661] [--workers 4] [--out runs]

Finished tasks are stored in <out>/<study>.jsonl and skipped when the command is repeated.
"""
import argparse, json, time
from multiprocessing import get_context
from pathlib import Path

PLAN = {'prediction': (661, [f'T{t}M{m}' for t in ('04', '12') for m in range(5)]),
        'selection': (400, ['T04NULL', 'T04M0', 'T12NULL', 'T12M0']),
        'graph': (30, ['T04M0', 'T04M2', 'T12M0', 'T12M2'])}


def work(job):
    import studies
    study, case, r = job; t = time.time()
    f = {'prediction': studies.prediction, 'selection': studies.selection, 'graph': studies.graph_pilot}[study]
    return dict(case=case, rep=r, rows=f(case, r), seconds=round(time.time() - t, 1))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('study', choices=PLAN); p.add_argument('--reps'); p.add_argument('--workers', type=int, default=4)
    p.add_argument('--out', default='runs'); a = p.parse_args()
    last, cases = PLAN[a.study]
    lo, hi = (int(v) for v in ((a.reps or f'1-{last}').split('-')*2)[:2])
    out = Path(a.out); out.mkdir(exist_ok=True); path = out/f'{a.study}.jsonl'
    done = {(d['case'], d['rep']) for d in map(json.loads, path.open())} if path.exists() else set()
    jobs = [(a.study, c, r) for r in range(lo, hi + 1) for c in cases if (c, r) not in done]
    print(len(done), 'finished,', len(jobs), 'to run')
    with path.open('a') as fp, get_context('spawn').Pool(a.workers) as pool:
        for i, d in enumerate(pool.imap_unordered(work, jobs), 1):
            print(json.dumps(d, default=float), file=fp, flush=True)
            if i <= 3 or i % 25 == 0 or i == len(jobs):
                print(time.strftime('%H:%M'), i, 'of', len(jobs), d['case'], d['rep'], d['seconds'], 's', flush=True)
