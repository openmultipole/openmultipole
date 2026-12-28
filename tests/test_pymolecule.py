"""pymolecule: reading GAMESS-US moments and the interface of the original scripts.

Energies are checked against multipole_energy(), whose tensors are derived independently with sympy, and against
values obtained with the original Fortran code.
"""
from pathlib import Path

import numpy as np
import pytest
from pyscf import gto, scf

import camm_pyscf as cp
from camm_pyscf.interaction import multipole_energy, multipole_potential
from pymolecule import PyMolecule, coor, field, multipoles

DATA = Path(__file__).parent / 'gamess'
SHIFT = np.array([0.0, 0.0, 8.0])                # bohr, separates the two water molecules
POINT = np.array([1.0, 2.0, 9.0])
NCOMP = [1, 4, 10, 20, 35, 56, 84, 120, 165, 220]
# the water outputs were made with CUM=.FALSE.
pytestmark = pytest.mark.filterwarnings('ignore:.*additive moments')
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
@pytest.mark.parametrize('name, natoms', [('akceptor.out', 3), ('donor.out', 3), ('uracyl-camm.out', 12), ('uracyl-camm.b1.out', 24)])
def test_gamess_moments(name, natoms):
    mol = load(name)
    assert mol.N == natoms
    assert np.shape(mol.CAMM) == (natoms, 220)
    assert [sum(k) for k in mol.CAMMmap] == [r for r in range(10) for _ in range((r + 1) * (r + 2) // 2)]
    assert np.sum(mol.CAMM, axis=0)[0] == pytest.approx(0, abs=1e-5)


def test_gamess_coordinates_are_in_bohr(acceptor):
    assert np.linalg.norm(acceptor.coor[1] - acceptor.coor[0]) == pytest.approx(0.957 / 0.529177, abs=0.01)


@pytest.mark.parametrize('name', ['akceptor.out', 'donor.out'])
def test_gamess_moments_equal_pyscf(name):
    """HF/aug-cc-pVDZ CAMM of the two programs; the additive moments in the output have to be converted."""
    with pytest.warns(UserWarning, match='additive moments'):
        mol = load(name)
    pm = gto.M(atom=[(int(z), tuple(r)) for z, r in zip(mol.nuclear, mol.coor)], unit='B', basis='aug-cc-pvdz',
               verbose=0)
    ref = cp.camm_dmtp(pm, scf.RHF(pm).run(conv_tol=1e-11).make_rdm1(), kmax=4)
    for n in ref.idx:
        np.testing.assert_allclose(mol.dmtp().component(n), ref.component(n), atol=3e-5)


def test_gamess_bond_centres():
    """With IBOND=1 the moments are at the atoms and bond midpoints; both sets give the same molecule."""
    atoms, bonds = load('uracyl-camm.out'), load('uracyl-camm.b1.out')
    assert bonds.elements[12:] == ['X'] * 12
    for mol in (atoms, bonds):
        mol.createMMM(np.zeros(3))
    np.testing.assert_allclose(bonds.MMM[:10], atoms.MMM[:10], atol=2e-3)


def test_gamess_without_moments():
    with pytest.raises(ValueError, match='no CAMM found'):
        load('h2o2-eds.out')


def test_loading_keeps_earlier_molecules():
    mol = load('uracyl-camm.out')
    load('akceptor.out')
    assert np.shape(mol.GAMESS.CAMM[-1]) == (12, 220)


def test_gamess_optimization(tmp_path):
    """The last geometry is taken, for any number of them."""
    lines = (DATA / 'uracyl-camm.out').read_text().splitlines(keepends=True)
    start = next(i for i, line in enumerate(lines) if line.split()[:3] == ['ATOM', 'ATOMIC', 'COORDINATES'])
    path = tmp_path / 'opt.out'
    path.write_text(''.join(lines[:start] + 9 * lines[start:start + 15] + lines[start:]))
    mol = load(path)
    assert mol.GAMESS.points >= 10
    assert mol.units == 'atomic'
    np.testing.assert_array_equal(mol.coor, load('uracyl-camm.out').coor)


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


def test_energy2d_truncated_by_exponent(acceptor, donor):
    ref = reference(acceptor, donor, 4, lmax=4).sum()
    assert multipoles.energy2D(acceptor, donor, 4).sum() == pytest.approx(ref, rel=1e-9)


def test_energy_truncated_by_moments_rank_9(acceptor, donor):
    e = multipoles.energy2D(acceptor, donor, 9, full=1)
    np.testing.assert_allclose(e[:5, :5], multipoles.energy2D(acceptor, donor, 4, full=1), rtol=1e-9)
    assert np.isfinite(e).all()


def test_energy1d_truncated_by_moments(acceptor, donor):
    ref = reference(acceptor, donor, 2)
    np.testing.assert_allclose(multipoles.energy1D(acceptor, donor, 2, full=1), ref, rtol=1e-9)


def test_energy_of_original_code():
    a, b = load('uracyl-camm.out'), load('uracyl-camm.out')
    b.translate([0, 0, 12])
    assert multipoles.energy(a, b, 4) == pytest.approx(0.012054334474677, rel=1e-10)
    assert multipoles.energy(a, b) == pytest.approx(0.011501912964272, rel=1e-10)


def test_energy_rank_too_high(acceptor, donor):
    with pytest.raises(ValueError, match='rank 12'):
        multipoles.energy(acceptor, donor, 12)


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
    np.testing.assert_allclose(np.array(acceptor.CAMM)[:, 1:4], dipoles @ coor.rotation(*ANGLES), atol=1e-12)


def test_centre_of_mass(acceptor):
    np.testing.assert_allclose(coor.COM(acceptor.coor, acceptor.nuclear), MASSES @ acceptor.coor / MASSES.sum())


def test_molecular_moments_of_gamess():
    """The dipole and quadrupole printed by GAMESS-US (debye, buckingham; traceless, about the centre of mass)."""
    mol = load('akceptor.out')
    mol.createMMM()
    x, y, z, xx, xy, yy, xz, yz, zz = [mol.MMM[mol.CAMMmap.index([s.count(c) for c in 'xyz'])]
                                       for s in 'x y z xx xy yy xz yz zz'.split()]
    np.testing.assert_allclose(np.array([x, y, z]) * 2.541746, [0, 1.041260, -1.697837], atol=2e-5)
    q = [xx - (yy + zz) / 2, yy - (xx + zz) / 2, zz - (xx + yy) / 2, 1.5 * xy, 1.5 * xz, 1.5 * yz]
    np.testing.assert_allclose(np.array(q) * 1.345034, [2.561659, -1.796560, -0.765099, 0, 0, -1.013948], atol=3e-5)


@pytest.mark.parametrize('origin', [None, np.zeros(3), [1.0, -2.0, 0.5]])
def test_additive_moments_and_back(acceptor, origin):
    expected = np.array(acceptor.CAMM)
    acceptor.createAMM(origin)
    acceptor.CAMM = np.zeros_like(expected)
    acceptor.createCAMM(origin)
    np.testing.assert_allclose(acceptor.CAMM, expected, atol=1e-8)


def test_pycamm_round_trip(acceptor, tmp_path):
    path = str(tmp_path / 'water.pycamm')
    acceptor.save(path, 'PYCAMM')
    copy = multipoles.PyMultipoles(path, 'PYCAMM')
    np.testing.assert_allclose(copy.CAMM, acceptor.CAMM, rtol=1e-6)
    assert copy.CAMMmap == acceptor.CAMMmap
    assert (copy.N, copy.nuclear) == (3, acceptor.nuclear)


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


def test_angles_give_the_rotation():
    for a in (ANGLES, (0.4, np.pi / 2, 0.0), (0.4, -np.pi / 2, 0.3)):
        A = coor.rotation(*a)
        np.testing.assert_allclose(coor.rotation(*coor.angles(A)), A, atol=1e-8)
