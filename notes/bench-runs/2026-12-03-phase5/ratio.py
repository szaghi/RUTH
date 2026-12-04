#!/usr/bin/env python3
"""RUTH / FLUME per kernel pair in each run of ruth_bench_phase5, and the median ratio (plan #1, G5).

Usage: python3 ratio.py DIR TAG [TAG...]   (reads DIR/<TAG>-bench5-*.txt, e.g. TAG = coregnu, corenvf, a30)"""
import glob
import statistics as st
import sys

PAIRS = [('flume_iso_llf', 'ruth_iso_llf'), ('flume_iso_hll', 'ruth_iso_hll'), ('flume_iso_hllc', 'ruth_iso_hllc'),
         ('flume_mhd_llf', 'ruth_mhd_llf'), ('flume_mhd_hll', 'ruth_mhd_hll'), ('flume_mhd_hlld', 'ruth_mhd_hlld'),
         ('flume_mhd_hlld', 'ruth_mhd_dispatch'), ('flume_glm_hlld', 'ruth_glm_hlld'),
         ('flume_eglm_hlld', 'ruth_eglm_hlld'), ('flume_backbone', 'ruth_backbone'),
         ('flume_mhdiso_hlld', 'ruth_mhdiso_hlld'), ('flume_mhdiso_hlld', 'ruth_mhdbaro_hlld')]
directory = sys.argv[1]
for tag in sys.argv[2:]:
    runs = []
    for f in sorted(glob.glob(f'{directory}/{tag}-bench5-*.txt')):
        with open(f) as fh:
            runs.append({ln.split()[0]: float(ln.split()[2]) for ln in fh if ln.strip() and not ln.startswith('#')})
    print(f'== {tag}: {len(runs)} runs; RUTH / FLUME per run, then the median ratio')
    for a, b in PAIRS:
        r = [x[b] / x[a] for x in runs]
        print(f'{b:20s} vs {a:18s} ' + ' '.join(f'{v:6.3f}' for v in r)
              + f'   median {st.median(r):6.3f}   FLUME {st.median([x[a] for x in runs]):8.3f} ns')
