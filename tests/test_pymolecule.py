"""Baseline tests of pymolecule as imported, run before any porting.

The multipole energies are checked against camm_pyscf, which implements the same expansion independently.
Known defects are strict xfails: fixing one makes its test fail until the marker is removed.

Run from the repository root, with pymolecule built and installed: python -m pytest pymolecule/tests
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from camm_pyscf.interaction import multipole_energy, multipole_potential
from pymolecule import PyMolecule, coor, fcoor, field, multipoles

DATA = Path(__file__).parents[1] / 'molecules'
SHIFT = np.array([0.0, 0.0, 8.0])                # bohr, separates the two water molecules
POINT = np.array([1.0, 2.0, 9.0])
NCOMP = [1, 4, 10, 20, 35, 56, 84, 120, 165, 220]
ANGLES = (0.3, -0.7, 1.1)
MASSES = np.array([15.99491, 1.007825, 1.007825])


def load(name):
    return multipoles.PyMultipoles(str(DATA / name), 'GAMESS')


@pytest.fixture
def acceptor():
    return load('akceptor.out')


@pytest.fixture
def donor():
    mol = load('donor.out')
    mol.translate(SHIFT)
    return mol


def moments(mol, rank):
    n = NCOMP[rank]
    return mol.coor, np.array(mol.CAMM)[:, :n], [tuple(k) for k in mol.CAMMmap[:n]]


def reference(a, b, rank, lmax=None):
    return multipole_energy(*moments(a, rank), *moments(b, rank), lmax=lmax)


# ------------------------------------------------------------------------------------------------ input
@pytest.mark.parametrize('name, natoms', [('akceptor.out', 3), ('donor.out', 3), ('uracyl-camm.out', 12)])
def test_gamess_moments(name, natoms):
    mol = load(name)
    assert mol.N == natoms
    assert np.shape(mol.CAMM) == (natoms, 220)
    assert [sum(k) for k in mol.CAMMmap] == [r for r in range(10) for _ in range((r + 1) * (r + 2) // 2)]
    assert np.sum(mol.CAMM, axis=0)[0] == pytest.approx(0, abs=1e-5)


def test_gamess_coordinates_are_in_bohr(acceptor):
    assert np.linalg.norm(acceptor.coor[1] - acceptor.coor[0]) == pytest.approx(0.957 / 0.529177, abs=0.01)


def test_gamess_eds_terms():
    eds = PyMolecule(str(DATA / 'h2o2-eds.out'), 'GAMESS').GAMESS.EDS
    assert eds['EDS_SCFmtp'][0] + eds['EDS_SCFpen'][0] == pytest.approx(eds['EDS_SCFel'][0], abs=1e-8)
    assert eds['EDS_SCF'][0] + eds['EDS_MP2corr'][0] == pytest.approx(eds['EDS_MP2'][0], abs=1e-8)


def test_xml_round_trip(acceptor, tmp_path):
    path = str(tmp_path / 'water.xml')
    acceptor.save(path, 'XML')
    copy = multipoles.PyMultipoles(path, 'XML')
    np.testing.assert_allclose(copy.coor, acceptor.coor, atol=1e-6)
    np.testing.assert_allclose(copy.CAMM, acceptor.CAMM, atol=1e-6)


# --------------------------------------------------------------------------------------------- energies
@pytest.mark.parametrize('rank', [0, 1, 2, 4, 6])
def test_energy(acceptor, donor, rank):
    ref = reference(acceptor, donor, rank, lmax=rank)
    np.testing.assert_allclose(multipoles.energy1D(acceptor, donor, rank), ref, rtol=1e-9)
    assert multipoles.energy(acceptor, donor, rank) == pytest.approx(ref.sum(), rel=1e-9)
    e3 = multipoles.energy3D(acceptor, donor, rank)
    np.testing.assert_allclose(e3.sum(axis=(0, 1)), ref, rtol=1e-9)
    assert multipoles.energy4D(acceptor, donor, rank).sum() == pytest.approx(ref.sum(), rel=1e-9)


@pytest.mark.parametrize('rank', [1, 2, 4])
def test_energy_truncated_by_moments(acceptor, donor, rank):
    ref = reference(acceptor, donor, rank).sum()
    assert multipoles.energy(acceptor, donor, rank, full=1) == pytest.approx(ref, rel=1e-9)
    assert multipoles.energy2D(acceptor, donor, rank, full=1).sum() == pytest.approx(ref, rel=1e-9)


@pytest.mark.xfail(strict=True, reason='energy2D sets the limit of the l2 loop from l2 itself')
def test_energy2d_truncated_by_exponent(acceptor, donor):
    ref = reference(acceptor, donor, 4, lmax=4).sum()
    assert multipoles.energy2D(acceptor, donor, 4).sum() == pytest.approx(ref, rel=1e-9)


@pytest.mark.xfail(strict=True, reason='factorial tables stop at 16, but full=1 at rank 9 needs 18')
def test_energy_truncated_by_moments_rank_9(acceptor, donor):
    assert np.isfinite(multipoles.energy(acceptor, donor, 9, full=1))


@pytest.mark.xfail(strict=True, reason='orders above the rank are written past the end of the result')
def test_energy1d_truncated_by_moments():
    # in a subprocess, because the original corrupts memory
    code = (f'import sys; sys.path.insert(0, {str(Path(__file__).parent)!r}); import test_pymolecule as t\n'
            'a, b = t.load("akceptor.out"), t.load("donor.out"); b.translate(t.SHIFT)\n'
            'm = t.multipoles\n'
            'assert abs(m.energy1D(a, b, 2, 1).sum() - m.energy(a, b, 2, 1)) < 1e-12')
    subprocess.run([sys.executable, '-c', code], check=True, capture_output=True)


@pytest.mark.xfail(strict=True, reason='asking for a rank above the available moments crashes Python')
def test_energy_rank_too_high():
    code = (f'import sys; sys.path.insert(0, {str(Path(__file__).parent)!r}); import test_pymolecule as t\n'
            'a, b = t.load("akceptor.out"), t.load("donor.out"); b.translate(t.SHIFT)\n'
            'try:\n    t.multipoles.energy(a, b, 12)\n'
            'except (ValueError, IndexError):\n    sys.exit(0)\n'
            'sys.exit(1)')
    subprocess.run([sys.executable, '-c', code], check=True, capture_output=True)


# ---------------------------------------------------------------------------------- potential and field
@pytest.mark.parametrize('rank', [0, 2, 4])
def test_potential(acceptor, rank):
    ref = multipole_potential(*moments(acceptor, rank), POINT).sum()
    assert field.potential(acceptor, POINT, rank) == pytest.approx(ref, rel=1e-9)


@pytest.mark.parametrize('rank', [0, 2, 4])
def test_field_is_minus_gradient_of_potential(acceptor, rank):
    h = 1e-3
    grad = [(field.potential(acceptor, POINT + d, rank) - field.potential(acceptor, POINT - d, rank)) / (2 * h)
            for d in h * np.eye(3)]
    np.testing.assert_allclose(field.field(acceptor, POINT, rank), -np.array(grad), atol=1e-8)


# ----------------------------------------------------------------------- transformations of the moments
def test_energy_invariant_to_rigid_motion(acceptor, donor):
    before = multipoles.energy1D(acceptor, donor, 6)
    for mol in (acceptor, donor):
        mol.rotate(*ANGLES)
        mol.translate([1.0, -2.0, 3.0])
    np.testing.assert_allclose(multipoles.energy1D(acceptor, donor, 6), before, atol=1e-14)


def test_dipoles_rotate_with_coordinates(acceptor):
    dipoles = np.array(acceptor.CAMM)[:, 1:4]
    acceptor.rotate(*ANGLES)
    np.testing.assert_allclose(np.array(acceptor.CAMM)[:, 1:4], dipoles @ fcoor.rotation(*ANGLES), atol=1e-12)


@pytest.mark.xfail(strict=True, reason='COM sums over all axes and returns a single number')
def test_centre_of_mass(acceptor):
    np.testing.assert_allclose(coor.COM(acceptor.coor, acceptor.nuclear), MASSES @ acceptor.coor / MASSES.sum())


@pytest.mark.xfail(strict=True, raises=ValueError, reason='"center == None" fails for an array')
def test_additive_moments_about_given_origin(acceptor):
    acceptor.createAMM(np.zeros(3))


@pytest.mark.xfail(strict=True, reason='AMM2CAMM reads the old CAMMs instead of the ones it is building')
def test_cumulative_from_additive(acceptor):
    acceptor.createAMM()
    expected = np.array(acceptor.CAMM)
    acceptor.CAMM = np.zeros_like(expected)
    acceptor.createCAMM()
    np.testing.assert_allclose(acceptor.CAMM, expected, atol=1e-8)


# ------------------------------------------------------------------------------------- other defects
@pytest.mark.xfail(strict=True, raises=AttributeError, reason='needs the attribute q, which loading does not set')
def test_pycamm_round_trip(acceptor, tmp_path):
    path = str(tmp_path / 'water.pycamm')
    acceptor.save(path, 'PYCAMM')
    np.testing.assert_allclose(multipoles.PyMultipoles(path, 'PYCAMM').CAMM, acceptor.CAMM, atol=1e-6)


@pytest.mark.xfail(strict=True, raises=NameError, reason='reduce is not imported in Python 3')
def test_coordinates_to_symbols():
    assert coor.Coordinates2Symbols([0, 1, 1]) == 'XYY'


# ------------------------------------------------------------------------------------------- geometry
def test_xyz_round_trip(tmp_path):
    mol = PyMolecule(str(DATA / 'uracyl.xyz'), 'XYZ')
    path = str(tmp_path / 'uracil.xyz')
    mol.save(path, 'XYZ')
    np.testing.assert_allclose(PyMolecule(path, 'XYZ').coor, mol.coor, atol=1e-5)


def test_align_recovers_rigid_motion():
    ref = PyMolecule(str(DATA / 'uracyl.xyz'), 'XYZ').coor
    assert coor.align(ref, coor.rotate(ref, 0.1, 0.2, 0.1) + 0.3)[-1] < 1e-6
