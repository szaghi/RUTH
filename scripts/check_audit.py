#!/usr/bin/env python3
"""Check that notes/adam-riemann-audit.md covers every Riemann routine of ADAM, and only routines that exist.

The audit pins one ADAM commit (a line ``ADAM commit: `<sha>` `` in the note). At that commit, every public procedure
of the audited files whose name matches ``riemann|hll|llf|backbone_flux`` must be a row of the note (else *missing*),
and every row must name a procedure defined in its file at that commit (else *stale*). A body file (``.INC``) has no
``public`` statement of its own: its public procedures are those that a module including it declares public.

Rows are the lines of the note's markdown tables whose first cell is a procedure name in backticks and whose second
cell is the file path (relative to ADAM's ``src/``) in backticks. Private routines may have rows too: they only need
to exist.

Usage: python3 scripts/check_audit.py --adam ~/fortran/adam [--note notes/adam-riemann-audit.md]
Exit status: 0 when nothing is missing or stale, 1 otherwise, 2 on a usage or git error.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

# the files of the plan's section 2 (szaghi/RUTH#1), plus the two copies the audit found outside it
AUDITED_FILES = (
    'app/flume/common/adam_flume_euler_library_body.INC',
    'app/flume/common/adam_flume_euler_iso_library_body.INC',
    'app/flume/common/adam_flume_mhd_riemann_library.F90',
    'app/flume/common/adam_flume_mhd_library.F90',
    'app/flume/common/adam_flume_mhd_iso_library_body.INC',
    'lib/common/adam_riemann_euler_library.F90',
    'app/prism/common/adam_prism_riemann_library.F90',
    'app/nasto/cpu/adam_nasto_cpu_cns.F90',
    'app/chase/common/adam_chase_riemann_library.F90',
)
NAME_PATTERN = re.compile(r'riemann|hll|llf|backbone_flux', re.IGNORECASE)
COMMIT_PATTERN = re.compile(r'ADAM commit:\s*`([0-9a-f]{7,40})`')
ROW_PATTERN = re.compile(r'^\|\s*`([A-Za-z_]\w*)`\s*\|\s*`([^`]+)`\s*\|')
PROCEDURE_PATTERN = re.compile(
    r'^\s*(?:(?:pure|elemental|impure|recursive|module)\s+)*(?:subroutine|(?:[\w(),=*\s]+\s+)?function)\s+([A-Za-z_]\w*)',
    re.IGNORECASE | re.MULTILINE,
)
END_PATTERN = re.compile(r'^\s*end\s*(?:subroutine|function)', re.IGNORECASE | re.MULTILINE)
INCLUDE_PATTERN = re.compile(r'^\s*#\s*include\s+"([^"]+)"', re.MULTILINE)


def git_show(adam: Path, commit: str, path: str) -> str:
    """Return the text of ``src/<path>`` at ``commit``."""
    result = subprocess.run(
        ['git', '-C', str(adam), 'show', f'{commit}:src/{path}'], capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        raise RuntimeError(f'git show {commit}:src/{path}: {result.stderr.strip()}')
    return result.stdout


def git_ls(adam: Path, commit: str, directory: str) -> list[str]:
    """Return the paths (relative to ``src/``) of the files of ``src/<directory>`` at ``commit``."""
    result = subprocess.run(
        ['git', '-C', str(adam), 'ls-tree', '--name-only', f'{commit}:src/{directory}'],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(f'git ls-tree {commit}:src/{directory}: {result.stderr.strip()}')
    return [f'{directory}/{name}' for name in result.stdout.split()]


def strip_comments(text: str) -> str:
    """Remove Fortran ``!`` comments (the audited files hold no ``!`` inside strings on declaration lines)."""
    return '\n'.join(line.split('!', 1)[0] for line in text.splitlines())


def public_names(text: str) -> set[str]:
    """Return the names listed in the ``public`` statements of a module source."""
    names: set[str] = set()
    joined = strip_comments(text).replace('&\n', ' ')
    for line in joined.splitlines():
        match = re.match(r'^\s*public\s*::\s*(.+)$', line, re.IGNORECASE)
        if match:
            names.update(name.strip().lower() for name in match.group(1).split(',') if name.strip())
    return names


def defined_procedures(text: str) -> set[str]:
    """Return the names of the subroutines and functions defined in a source (``end`` lines excluded)."""
    code = strip_comments(text)
    names = set()
    for match in PROCEDURE_PATTERN.finditer(code):
        line_start = code.rfind('\n', 0, match.start()) + 1
        if END_PATTERN.match(code, line_start):
            continue
        names.add(match.group(1).lower())
    return names


def required_rows(adam: Path, commit: str) -> dict[tuple[str, str], str]:
    """Return ``{(file, name): file}`` for every public Riemann procedure of the audited files."""
    required: dict[tuple[str, str], str] = {}
    for path in AUDITED_FILES:
        text = git_show(adam, commit, path)
        defined = defined_procedures(text)
        if path.endswith('.INC'):
            public: set[str] = set()
            body = Path(path).name
            for other in git_ls(adam, commit, str(Path(path).parent)):
                if other.endswith('.F90'):
                    source = git_show(adam, commit, other)
                    if body in INCLUDE_PATTERN.findall(source):
                        public |= public_names(source)
        else:
            public = public_names(text)
        for name in sorted(defined & public):
            if NAME_PATTERN.search(name):
                required[(path, name)] = path
    return required


def note_rows(note: Path) -> tuple[str, set[tuple[str, str]]]:
    """Return the pinned commit and the ``(file, name)`` rows of the audit note."""
    text = note.read_text(encoding='utf-8')
    match = COMMIT_PATTERN.search(text)
    if not match:
        raise RuntimeError(f'{note}: no line "ADAM commit: `<sha>`"')
    rows = set()
    for line in text.splitlines():
        row = ROW_PATTERN.match(line)
        if row:
            rows.add((row.group(2), row.group(1).lower()))
    return match.group(1), rows


def main() -> int:
    """Compare the note with ADAM at the pinned commit and print the verdict."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--adam', type=Path, required=True, help='ADAM working copy (any branch: the commit is pinned)')
    parser.add_argument('--note', type=Path, default=Path('notes/adam-riemann-audit.md'), help='audit note')
    args = parser.parse_args()
    try:
        commit, rows = note_rows(args.note)
        required = required_rows(args.adam.expanduser(), commit)
        defined = {path: defined_procedures(git_show(args.adam.expanduser(), commit, path)) for path in AUDITED_FILES}
    except (OSError, RuntimeError) as error:
        print(f'check_audit: {error}', file=sys.stderr)
        return 2
    missing = sorted(set(required) - rows)
    stale = sorted(row for row in rows if row[0] not in defined or row[1] not in defined[row[0]])
    for path, name in missing:
        print(f'missing: {name} ({path})')
    for path, name in stale:
        print(f'stale: {name} ({path})')
    print(f'ADAM {commit}: {len(required)} public routines required, {len(rows)} rows; '
          f'{len(missing)} missing, {len(stale)} stale')
    return 0 if not missing and not stale else 1


if __name__ == '__main__':
    sys.exit(main())
