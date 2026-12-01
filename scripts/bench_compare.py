#!/usr/bin/env python3
"""Spread, baseline and comparison of ruth_bench_euler runs (plan szaghi/RUTH#1, steps 1.3 and 3.6).

A run is the output of one whole-program execution of ``exe-bench/ruth_bench_euler``: comment lines start with ``#``,
every other line is ``kernel nv median_ns min_ns max_ns``. A kernel is identified by ``kernel nv`` (e.g. ``hllc 5``).

Subcommands:

``spread RUN RUN RUN [--max-spread F]``
    For each kernel, the median of every run and their spread ``max / min - 1``. Exit 1 if a spread exceeds ``F``
    (default 0.05: the GPU criterion of step 1.3; the core criterion is 0.10).
``baseline RUN RUN RUN --machine NAME [--max-spread F] > FILE``
    Write a baseline: for each kernel, the median of the run medians and the spread. Refuses (exit 1) when a spread
    exceeds ``F``: a baseline with a wider spread cannot carry a 3 % gate.
``ratios RUN [RUN ...] [--limit L]``
    Step 3.6: for each width, the median over the runs of RUTH's kernels over their FLUME twins (`ruth_llf`/`llf`,
    `ruth_hll`/`hll`, `ruth_hllc`/`hllc`: the price of the `nv` dummy, decision D3) and of the dispatcher over static
    binding (`ruth_dispatch`/`ruth_hllc`: decision D4). Exit 1 if any ratio exceeds L (default 1.03).
``compare --baseline FILE RUN [RUN ...] [--tolerance T]``
    For each kernel of the baseline, the median of the runs' medians over the baseline's median. Exit 1 if any ratio
    exceeds ``1 + T + spread`` (T default 0.03, the plan's performance gate), or if a kernel is missing from the runs.
"""

from __future__ import annotations

import argparse
import statistics
import sys
from pathlib import Path

Kernel = tuple[str, int]


def read_run(path: Path) -> dict[Kernel, float]:
    """Return ``{(kernel, nv): median_ns}`` of one run file."""
    medians: dict[Kernel, float] = {}
    for number, line in enumerate(path.read_text(encoding='utf-8').splitlines(), start=1):
        fields = line.split()
        if not fields or fields[0].startswith('#'):
            continue
        if len(fields) != 5:
            raise ValueError(f'{path}:{number}: expected "kernel nv median min max", got {line!r}')
        medians[(fields[0], int(fields[1]))] = float(fields[2])
    if not medians:
        raise ValueError(f'{path}: no kernel line')
    return medians


def spreads(runs: list[dict[Kernel, float]]) -> dict[Kernel, tuple[list[float], float]]:
    """Return ``{kernel: (medians of the runs, spread)}`` over the kernels every run holds."""
    common = set(runs[0]).intersection(*runs[1:])
    result = {}
    for kernel in sorted(common, key=lambda k: (k[1], k[0])):
        values = [run[kernel] for run in runs]
        result[kernel] = (values, max(values) / min(values) - 1.0)
    return result


def read_baseline(path: Path) -> dict[Kernel, tuple[float, float]]:
    """Return ``{kernel: (median_ns, spread)}`` of a baseline file."""
    baseline: dict[Kernel, tuple[float, float]] = {}
    for line in path.read_text(encoding='utf-8').splitlines():
        fields = line.split()
        if not fields or fields[0].startswith('#'):
            continue
        baseline[(fields[0], int(fields[1]))] = (float(fields[2]), float(fields[3]))
    return baseline


def command_spread(args: argparse.Namespace) -> int:
    """Print the spread of each kernel over the runs."""
    table = spreads([read_run(path) for path in args.runs])
    print(f'{"kernel":>8} {"nv":>3} ' + ' '.join(f'{"run" + str(i + 1):>9}' for i in range(len(args.runs))) + '   spread')
    worst = 0.0
    for (name, nv), (values, spread) in table.items():
        worst = max(worst, spread)
        flag = '' if spread <= args.max_spread else '  > max'
        print(f'{name:>8} {nv:>3} ' + ' '.join(f'{value:9.4f}' for value in values) + f' {100 * spread:7.2f} %{flag}')
    print(f'largest spread {100 * worst:.2f} % (max {100 * args.max_spread:.0f} %)')
    return 0 if worst <= args.max_spread else 1


def command_baseline(args: argparse.Namespace) -> int:
    """Write a baseline from the runs, refusing a spread above the maximum."""
    table = spreads([read_run(path) for path in args.runs])
    wide = [kernel for kernel, (_, spread) in table.items() if spread > args.max_spread]
    if wide:
        names = ', '.join(f'{name} {nv}' for name, nv in wide)
        print(f'bench_compare: spread above {100 * args.max_spread:.0f} % for {names}: no baseline', file=sys.stderr)
        return 1
    headers = [line for line in args.runs[0].read_text(encoding='utf-8').splitlines() if line.startswith('# ruth')]
    print(f'# baseline of ruth_bench_euler on {args.machine}, {len(args.runs)} whole-program runs')
    for header in headers:
        print(f'# run 1 header: {header[2:]}')
    print('# kernel nv median_ns spread')
    for (name, nv), (values, spread) in table.items():
        print(f'{name} {nv} {statistics.median(values):.4f} {spread:.4f}')
    return 0


def command_compare(args: argparse.Namespace) -> int:
    """Compare runs with a baseline, kernel by kernel."""
    baseline = read_baseline(args.baseline)
    runs = [read_run(path) for path in args.runs]
    failures = 0
    print(f'{"kernel":>8} {"nv":>3} {"baseline":>9} {"now":>9}  ratio  limit')
    for (name, nv), (reference, spread) in sorted(baseline.items(), key=lambda item: (item[0][1], item[0][0])):
        values = [run[(name, nv)] for run in runs if (name, nv) in run]
        if len(values) != len(runs):
            print(f'{name:>8} {nv:>3} missing from {len(runs) - len(values)} run(s)')
            failures += 1
            continue
        now = statistics.median(values)
        ratio = now / reference
        limit = 1.0 + args.tolerance + spread
        flag = '' if ratio <= limit else '  SLOWER'
        failures += ratio > limit
        print(f'{name:>8} {nv:>3} {reference:9.4f} {now:9.4f} {ratio:6.3f} {limit:6.3f}{flag}')
    print(f'{failures} kernel(s) beyond the limit')
    return 0 if failures == 0 else 1


RATIO_PAIRS = (('ruth_llf', 'llf'), ('ruth_hll', 'hll'), ('ruth_hllc', 'hllc'), ('ruth_dispatch', 'ruth_hllc'),
               ('inst_llf', 'llf'), ('inst_hll', 'hll'), ('inst_hllc', 'hllc'),
               ('ruth_llf', 'inst_llf'), ('ruth_hll', 'inst_hll'), ('ruth_hllc', 'inst_hllc'))


def command_ratios(args: argparse.Namespace) -> int:
    """Print RUTH's kernels over FLUME's twins and the dispatcher over static binding, per width."""
    runs = [read_run(path) for path in args.runs]
    widths = sorted({nv for run in runs for (_, nv) in run})
    print(f'{"ratio":>26} ' + ' '.join(f'{"nv=" + str(nv):>8}' for nv in widths))
    beyond = 0
    for num, den in RATIO_PAIRS:
        cells = []
        if not all((num, nv) in run and (den, nv) in run for run in runs for nv in widths):
            continue  # a run of an older bench, without the instances of step 3.8
        for nv in widths:
            a = statistics.median(run[(num, nv)] for run in runs)
            b = statistics.median(run[(den, nv)] for run in runs)
            ratio = a / b
            beyond += ratio > args.limit
            cells.append(f'{ratio:7.3f}' + ('*' if ratio > args.limit else ' '))
        print(f'{num + " / " + den:>26} ' + ' '.join(cells))
    print(f'{beyond} ratio(s) above {args.limit} (marked *)')
    return 0 if beyond == 0 else 1


def main() -> int:
    """Parse the command line and run the subcommand."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest='command', required=True)
    spread = sub.add_parser('spread', help='spread of each kernel over runs')
    spread.add_argument('runs', type=Path, nargs='+')
    spread.add_argument('--max-spread', type=float, default=0.05)
    base = sub.add_parser('baseline', help='write a baseline from runs')
    base.add_argument('runs', type=Path, nargs='+')
    base.add_argument('--machine', required=True)
    base.add_argument('--max-spread', type=float, default=0.05)
    ratios = sub.add_parser('ratios', help="RUTH's kernels over FLUME's, the dispatcher over static binding")
    ratios.add_argument('runs', type=Path, nargs='+')
    ratios.add_argument('--limit', type=float, default=1.03)
    compare = sub.add_parser('compare', help='compare runs with a baseline')
    compare.add_argument('runs', type=Path, nargs='+')
    compare.add_argument('--baseline', type=Path, required=True)
    compare.add_argument('--tolerance', type=float, default=0.03)
    args = parser.parse_args()
    try:
        commands = {'spread': command_spread, 'baseline': command_baseline, 'compare': command_compare,
                    'ratios': command_ratios}
        return commands[args.command](args)
    except (OSError, ValueError, KeyError) as error:
        print(f'bench_compare: {error}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
