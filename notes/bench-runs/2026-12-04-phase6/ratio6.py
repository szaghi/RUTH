#!/usr/bin/env python3
"""ruth_bench_phase6: hllc_fast / hllc per width in each run, and the median ratio (plan #1, step 6.4).

Usage: python3 ratio6.py DIR TAG [TAG...]   (reads DIR/<TAG>-bench6-*.txt)"""
import glob
import statistics as st
import sys

directory = sys.argv[1]
for tag in sys.argv[2:]:
    runs = []
    for f in sorted(glob.glob(f'{directory}/{tag}-bench6-*.txt')):
        with open(f) as fh:
            runs.append({(ln.split()[0], ln.split()[1]): float(ln.split()[2]) for ln in fh
                         if ln.strip() and not ln.startswith('#')})
    print(f'== {tag}: {len(runs)} runs; hllc_fast / hllc per run, the median ratio, the verbatim median')
    for nv in ('5', '6', '9', '10'):
        r = [x[('hllc_fast', nv)] / x[('hllc', nv)] for x in runs]
        print(f'nv {nv:>2s} ' + ' '.join(f'{v:6.3f}' for v in r) + f'   median {st.median(r):6.3f}'
              + f'   hllc {st.median([x[("hllc", nv)] for x in runs]):8.3f} ns')
    others = [k for k in runs[0] if k[0] not in ('hllc', 'hllc_fast')]
    print('   width-5 kernels, median ns and ratio to hllc nv 5: ' + ', '.join(
        f'{k[0]} {st.median([x[k] for x in runs]):.1f} ({st.median([x[k] / x[("hllc", "5")] for x in runs]):.2f})'
        for k in others))
