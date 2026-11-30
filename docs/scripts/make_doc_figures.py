#!/usr/bin/env python3
"""Figures of RUTH's documentation, drawn from the output of the verification programs.

Usage:
    exe/ruth_vv_riemann DATA_DIR                    # writes exact-test1.dat ... exact-test5.dat
    PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data DATA_DIR [--out docs/public/verification]

Figures:
    exact-test<n>-{light,dark}.png: density, velocity, pressure and specific internal energy of the exact solution
    of Toro's test n (Toro 2009, Table 4.1) at the book's output time, from ruth_vv_riemann.

``PYTHONNOUSERSITE=1``: on the owner's workstation the user-site NumPy 2 breaks the system matplotlib.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

TESTS = {
    1: 'Test 1, Sod: left rarefaction, contact, right shock (t = 0.25)',
    2: 'Test 2, 123 problem: two rarefactions, near-vacuum (t = 0.15)',
    3: 'Test 3, left blast wave: strong shock (t = 0.012)',
    4: 'Test 4, right blast wave: strong shock to the left (t = 0.035)',
    5: 'Test 5, collision of the shocks of 3 and 4 (t = 0.035)',
}
THEMES = {
    'light': {'fg': '#1f2328', 'grid': '#d0d7de', 'line': '#b3361f'},
    'dark': {'fg': '#e6edf3', 'grid': '#30363d', 'line': '#f0794f'},
}
FIELDS = (('density', 1), ('velocity', 2), ('pressure', 3), ('specific internal energy', 4))


def read(path: Path) -> list[list[float]]:
    """Return the columns of a ruth_vv_riemann data file."""
    rows = [[float(v) for v in line.split()] for line in path.read_text().splitlines() if not line.startswith('#')]
    return [list(column) for column in zip(*rows, strict=True)]


def draw(columns: list[list[float]], title: str, theme: dict[str, str], out: Path) -> None:
    """Draw the four fields of one test in a 2 x 2 grid, transparent background."""
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 5.6), sharex=True)
    for axis, (name, index) in zip(axes.flat, FIELDS, strict=True):
        axis.plot(columns[0], columns[index], color=theme['line'], linewidth=1.6)
        axis.set_title(name, color=theme['fg'], fontsize=10)
        axis.grid(color=theme['grid'], linewidth=0.6)
        axis.tick_params(colors=theme['fg'], labelsize=8)
        for spine in axis.spines.values():
            spine.set_color(theme['grid'])
    for axis in axes[1]:
        axis.set_xlabel('x', color=theme['fg'], fontsize=9)
    fig.suptitle(title, color=theme['fg'], fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=150, transparent=True)
    plt.close(fig)


def main() -> int:
    """Draw every figure whose data is present."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--data', type=Path, required=True, help='directory of the ruth_vv_riemann output')
    parser.add_argument('--out', type=Path, default=Path('docs/public/verification'), help='output directory')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    drawn = 0
    for test, title in TESTS.items():
        path = args.data / f'exact-test{test}.dat'
        if not path.exists():
            print(f'make_doc_figures: {path} missing', file=sys.stderr)
            return 1
        columns = read(path)
        for name, theme in THEMES.items():
            draw(columns, title, theme, args.out / f'exact-test{test}-{name}.png')
            drawn += 1
    print(f'make_doc_figures: {drawn} figures in {args.out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
