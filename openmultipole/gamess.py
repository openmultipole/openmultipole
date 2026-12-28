"""Atomic multipole moments from the output files of GAMESS-US.

GAMESS-US prints CAMM for the densities it evaluates properties for, with the input group

    $ELMOM IAMM=n CUM=.TRUE. $END

n being the highest rank.  read_gamess() returns them as a DistributedMultipoles, so that they can be combined with moments
calculated with PySCF:

    A = om.read_gamess('mol1.out')
    B = om.read_gamess('mol2.out')
    E = om.interaction(A, B, lmax=4)
"""
import re
import warnings

import numpy as np

from .dmtp import DistributedMultipoles

_TITLE = re.compile(r'(CUMULATIVE|ADDITIVE) ATOMIC MULTIPOLES$')
_HEADING = re.compile(r'(CHARGES|COORDINATES|[A-Z]+POLES|N_\d+|MOMENTS OF RANK \d+)$')


def _exponents(label):
    """Exponents of a component: 'XXZ' or '(2,0,1)' -> (2, 0, 1)."""
    if label.startswith('('):
        return tuple(int(k) for k in label.strip('()').split(','))
    return tuple(label.count(axis) for axis in 'XYZ')


def _read_table(lines, start):
    """One set of moments, printed below the title in lines[start]: symbols, coordinates, moments, exponents."""
    rows = (line.strip() for line in lines[start + 1:])
    rows = (row for row in rows if row and set(row) != {'-'})
    n = None
    symbols, coords, idx, columns = [], None, [], []

    def block():
        """The next line for each centre: symbol and numbers."""
        words = [next(rows).split() for _ in range(n)]
        return [w[0] for w in words], np.array([[float(x) for x in w[1:]] for w in words])

    for row in rows:
        if row.startswith('NUMBER OF CENTERS'):
            n = int(row.split()[3].strip('=')) if '=' in row else int(next(rows))
        elif row.split() == ['CHARGES', 'COORDINATES']:
            next(rows)                                            # X Y Z
            symbols, values = block()
            idx, columns, coords = [(0, 0, 0)], [values[:, :1]], values[:, 1:]
        elif row == 'COORDINATES':
            next(rows)
            symbols, coords = block()
        elif row == 'CHARGES':
            symbols, values = block()
            idx.append((0, 0, 0))
            columns.append(values)
        elif re.match(r'[XYZ]+( |$)|\(', row):
            idx += [_exponents(label) for label in row.split()]
            columns.append(block()[1])
        elif not _HEADING.match(row):
            break
    return symbols, coords, np.hstack(columns), idx


def _geometry(lines):
    """Symbols and coordinates (bohr) of the last geometry, printed with more digits than with the moments."""
    start = max((i for i, line in enumerate(lines)
                 if line.split() == ['ATOM', 'ATOMIC', 'COORDINATES', '(BOHR)']), default=None)
    if start is None:
        return [], np.zeros((0, 3))
    atoms = []
    for line in lines[start + 2:]:
        if len(line.split()) != 5:
            break
        atoms.append(line.split())
    return [a[0] for a in atoms], np.array([[float(x) for x in a[2:]] for a in atoms])


def _expansion_point(lines):
    """The point (bohr) about which additive moments are given: that of the molecular moments printed above."""
    points = []
    start = max((i for i, line in enumerate(lines) if line.strip() == 'ELECTROSTATIC MOMENTS'), default=len(lines))
    for i in range(start, len(lines)):
        if re.match(r'\s*POINT\s+\d+\s+X\s+Y\s+Z', lines[i]):
            points.append([float(x) for x in lines[i + 1].split()[:3]])
    if len(points) != 1:
        raise ValueError('cannot tell the origin of the additive moments; use CUM=.TRUE.')
    return points[0]


def read_gamess(filename, index=-1, name=None):
    """Read atomic multipole moments from an output file of GAMESS-US.

    index : which set of moments to read, if there are more; e.g. an MP2 calculation with MP2PRP=.T. gives
        those of the HF density (0) and of the relaxed MP2 density (1, also the default -1, i.e. the last);
        None returns a list of all sets.
    name : name of the set (default: the file name)

    Returns a DistributedMultipoles; its columns are in the order of the output and labelled by idx.  With IBOND=1 the sites are
    the atoms and the bond midpoints, and the structure has only the atoms.  Additive moments (CUM=.FALSE.), which
    are all about one point, are converted to CAMM, with a warning."""
    with open(filename) as f:
        lines = f.read().splitlines()
    titles = [i for i, line in enumerate(lines) if _TITLE.match(line.strip())]
    if not titles:
        raise ValueError(f'{filename}: no CAMM found')
    name = str(filename) if name is None else name
    if index is None:
        return [_read_set(lines, start, filename, name) for start in titles]
    return _read_set(lines, titles[index], filename, name)


def _read_set(lines, start, filename, name):
    symbols, coords, M, idx = _read_table(lines, start)
    atoms, structure = _geometry(lines[:start])
    if len(structure) and len(structure) <= len(coords) and np.allclose(structure, coords[:len(structure)], atol=1e-4):
        coords = np.vstack([structure, coords[len(structure):]])
    else:
        atoms, structure = symbols, coords
    if lines[start].split()[0] == 'ADDITIVE':
        warnings.warn(f'{filename}: additive moments (CUM=.FALSE.) are converted to CAMM', stacklevel=3)
        origin = _expansion_point(lines[:start])
        M = DistributedMultipoles(np.tile(origin, (len(coords), 1)), M, idx).recentered(coords).M
    return DistributedMultipoles(coords, M, idx, structure, atoms, name, 'CAMM')
