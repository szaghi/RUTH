#!/usr/bin/env python3
"""Figures of RUTH's documentation, drawn from the output of the verification programs.

Usage:
    exe/ruth_vv_riemann DATA_DIR                    # writes exact-test1.dat ... exact-test5.dat
    exe/ruth_vv_euler1d DATA_DIR                    # writes euler1d-test1.dat ... euler1d-test5.dat
    exe/ruth_vv_euler2d DATA_DIR                    # writes euler2d-config3.dat
    exe/ruth_vv_amos3d  DATA_DIR                    # writes amos3d-spatial.dat and amos3d-temporal.dat
    PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data DATA_DIR [--out docs/public/verification]

Figures (each in a light and a dark variant):
    exact-test<n>: density, velocity, pressure and specific internal energy of the exact solution of Toro's test n
    (Toro 2009, Table 4.1) at the book's output time, from ruth_vv_riemann;
    euler1d-test<n>: the density of the harness of step 2.4 at N = 200, first and fifth order, against the exact one;
    euler2d-config3: the density of Lax & Liu's configuration 3 at t = 0.3, 100 x 100 cells, fifth order;
    amos3d: two-panel 3-D fifth-order spatial convergence (Euler, MHD, 9-wave GLM, Maxwell) and SELAH stage-time vs
    frozen-time temporal order, from ruth_vv_amos3d.
A figure whose data file is missing is skipped with a note.

``PYTHONNOUSERSITE=1``: on the owner's workstation the user-site NumPy 2 breaks the system matplotlib.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use('Agg')
import matplotlib.pyplot as plt

TESTS = {
    1: 'Test 1, Sod: left rarefaction, contact, right shock (t = 0.25)',
    2: 'Test 2, 123 problem: two rarefactions, near-vacuum (t = 0.15)',
    3: 'Test 3, left blast wave: strong shock (t = 0.012)',
    4: 'Test 4, right blast wave: strong shock to the left (t = 0.035)',
    5: 'Test 5, collision of the shocks of 3 and 4 (t = 0.035)',
}
THEMES = {
    'light': {
        'fg': '#1f2328',
        'grid': '#d0d7de',
        'line': '#b3361f',
        'teal': '#006d63',
        'amber': '#b35900',
        'slate': '#44546f',
    },
    'dark': {
        'fg': '#e6edf3',
        'grid': '#30363d',
        'line': '#f0794f',
        'teal': '#45e3c8',
        'amber': '#f5a642',
        'slate': '#93a8d8',
    },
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


def draw_1d(columns: list[list[float]], title: str, theme: dict[str, str], out: Path) -> None:
    """Density of the harness, first and fifth order, against the exact solution."""
    fig, axis = plt.subplots(figsize=(7.5, 3.8))
    axis.plot(columns[0], columns[1], color=theme['fg'], linewidth=1.0, label='exact')
    axis.plot(columns[0], columns[2], 'o', color=theme['grid'], markersize=2.2, label='first order')
    axis.plot(columns[0], columns[3], 'o', color=theme['line'], markersize=2.2, label='fifth order')
    axis.set_title(title, color=theme['fg'], fontsize=10)
    axis.set_xlabel('x', color=theme['fg'], fontsize=9)
    axis.set_ylabel('density', color=theme['fg'], fontsize=9)
    axis.grid(color=theme['grid'], linewidth=0.6)
    axis.tick_params(colors=theme['fg'], labelsize=8)
    for spine in axis.spines.values():
        spine.set_color(theme['grid'])
    legend = axis.legend(fontsize=8, frameon=False)
    for text in legend.get_texts():
        text.set_color(theme['fg'])
    fig.tight_layout()
    fig.savefig(out, dpi=150, transparent=True)
    plt.close(fig)


def draw_2d(columns: list[list[float]], title: str, theme: dict[str, str], out: Path) -> None:
    """Density contours of a square grid of (x, y, rho) rows, x fastest."""
    n = round(len(columns[0]) ** 0.5)
    x = [columns[0][i] for i in range(n)]
    rho = [columns[2][j * n:(j + 1) * n] for j in range(n)]
    fig, axis = plt.subplots(figsize=(5.2, 4.8))
    axis.contour(x, x, rho, levels=30, colors=theme['line'], linewidths=0.7)
    axis.set_aspect('equal')
    axis.set_title(title, color=theme['fg'], fontsize=10)
    axis.tick_params(colors=theme['fg'], labelsize=8)
    for spine in axis.spines.values():
        spine.set_color(theme['grid'])
    fig.tight_layout()
    fig.savefig(out, dpi=150, transparent=True)
    plt.close(fig)


def draw_amos3d(
    spatial: list[list[float]], temporal: list[list[float]], theme: dict[str, str], out: Path
) -> None:
    """Two-panel 3-D fifth-order spatial convergence across systems and SELAH stage-time temporal convergence."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(10.2, 4.1))

    hs = spatial[0]
    series = (
        (spatial[1], 'Euler HLLC (3-D MMS)', theme['line'], 'o-'),
        (spatial[2], '8-wave MHD HLLD (div B = 0)', theme['teal'], 's-'),
        (spatial[3], '9-wave GLM-HLLD (div B != 0)', theme['amber'], '^-'),
        (spatial[4], '3-D Maxwell HLL (oblique EM)', theme['slate'], 'd-'),
    )
    for vals, label, col, style in series:
        ax0.loglog(hs, vals, style, color=col, linewidth=1.7, markersize=5.0, label=label)
    ref5 = [spatial[1][1] * ((h / hs[1]) ** 5) * 0.55 for h in hs]
    ax0.loglog(hs, ref5, '--', color=theme['fg'], linewidth=1.0, alpha=0.75, label='O(h^5) reference')
    ax0.invert_xaxis()
    ax0.set_xticks(hs)
    ax0.set_xticklabels(['1/8', '1/16', '1/32'])
    ax0.xaxis.set_minor_locator(plt.NullLocator())
    ax0.set_title('3-D fifth-order spatial convergence (AMOS)', color=theme['fg'], fontsize=10)
    ax0.set_xlabel('resolution h / lambda_min (8, 16, 32 cells / wave)', color=theme['fg'], fontsize=9)
    ax0.set_ylabel('3-D L2 error', color=theme['fg'], fontsize=9)

    dts = temporal[0]
    ax1.loglog(
        dts,
        temporal[1],
        'o-',
        color=theme['teal'],
        linewidth=1.8,
        markersize=5.2,
        label='stage time t_n + c_k dt (O(dt^3))',
    )
    ax1.loglog(
        dts,
        temporal[2],
        's--',
        color=theme['line'],
        linewidth=1.8,
        markersize=5.2,
        label='frozen t_n across stages (O(dt))',
    )
    ref3 = [temporal[1][1] * ((dt / dts[1]) ** 3) * 0.55 for dt in dts]
    ref1 = [temporal[2][1] * (dt / dts[1]) * 1.45 for dt in dts]
    ax1.loglog(dts, ref3, ':', color=theme['fg'], linewidth=1.0, alpha=0.75, label='O(dt^3) / O(dt) slopes')
    ax1.loglog(dts, ref1, ':', color=theme['fg'], linewidth=1.0, alpha=0.75)
    ax1.invert_xaxis()
    ax1.set_xticks(dts)
    ax1.set_xticklabels([f'{dt:.4f}' for dt in dts])
    ax1.xaxis.set_minor_locator(plt.NullLocator())
    ax1.set_title('SELAH SSP-RK(3,3) stage-time forcing', color=theme['fg'], fontsize=10)
    ax1.set_xlabel('time step dt', color=theme['fg'], fontsize=9)
    ax1.set_ylabel('temporal L2 error vs dt_ref', color=theme['fg'], fontsize=9)

    for axis in (ax0, ax1):
        axis.grid(color=theme['grid'], linewidth=0.6)
        axis.tick_params(colors=theme['fg'], labelsize=8)
        for spine in axis.spines.values():
            spine.set_color(theme['grid'])
        legend = axis.legend(fontsize=7.6, frameon=False)
        for text in legend.get_texts():
            text.set_color(theme['fg'])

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
    jobs = []
    for test, title in TESTS.items():
        jobs.append((f'exact-test{test}', draw, title))
        jobs.append((f'euler1d-test{test}', draw_1d, title.split(':')[0] + ': exact flux in the harness, N = 200'))
    jobs.append(('euler2d-config3', draw_2d, 'Configuration 3 (Lax & Liu), t = 0.3, fifth order'))
    for stem, painter, title in jobs:
        path = args.data / f'{stem}.dat'
        if not path.exists():
            print(f'make_doc_figures: {path} missing, {stem} skipped', file=sys.stderr)
            continue
        columns = read(path)
        for name, theme in THEMES.items():
            painter(columns, title, theme, args.out / f'{stem}-{name}.png')
            drawn += 1
    sp_path = args.data / 'amos3d-spatial.dat'
    tm_path = args.data / 'amos3d-temporal.dat'
    if sp_path.exists() and tm_path.exists():
        sp_cols = read(sp_path)
        tm_cols = read(tm_path)
        for name, theme in THEMES.items():
            draw_amos3d(sp_cols, tm_cols, theme, args.out / f'amos3d-{name}.png')
            drawn += 1
    else:
        print(f'make_doc_figures: {sp_path} missing, amos3d skipped', file=sys.stderr)
    print(f'make_doc_figures: {drawn} figures in {args.out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
