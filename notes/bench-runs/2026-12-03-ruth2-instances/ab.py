#!/usr/bin/env python3
"""A/B of ruth_bench_euler runs: ab.py --a main-*.txt --b step-*.txt

Per kernel and width: the median over runs of each run's median (ns per face), the ratio B/A, and A's spread over runs
((max - min) / min of the per-run medians). Gate: B/A <= 1.03 + spread(A) for RUTH's kernels; FLUME's frozen kernels
are the same source in both binaries and are printed as the drift control.
"""
import argparse
import statistics


def read(path):
    out = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        k, nv, med = line.split()[:3]
        out[(k, int(nv))] = float(med)
    return out


ap = argparse.ArgumentParser()
ap.add_argument('--a', nargs='+', required=True)
ap.add_argument('--b', nargs='+', required=True)
args = ap.parse_args()
A = [read(p) for p in args.a]
B = [read(p) for p in args.b]
keys = list(A[0])
fails = 0
print(f'# runs: A {len(A)}, B {len(B)}; gate B/A <= 1.03 + spread(A) for RUTH kernels')
print(f'{"kernel":14s} {"nv":>3s} {"A_ns":>9s} {"B_ns":>9s} {"B/A":>7s} {"spreadA":>8s}  verdict')
worst = 0.0
for key in keys:
    a = [r[key] for r in A]
    b = [r[key] for r in B]
    ma, mb = statistics.median(a), statistics.median(b)
    spread = (max(a) - min(a)) / min(a)
    ratio = mb / ma
    ruth = key[0].startswith(('ruth_', 'inst_'))
    ok = ratio <= 1.03 + spread
    verdict = ('ok' if ok else 'SLOWER') if ruth else 'control'
    if ruth:
        worst = max(worst, ratio)
        fails += not ok
    print(f'{key[0]:14s} {key[1]:3d} {ma:9.4f} {mb:9.4f} {ratio:7.4f} {spread:8.4f}  {verdict}')
print(f'# worst RUTH ratio {worst:.4f}; kernels beyond the gate: {fails}')
raise SystemExit(1 if fails else 0)
