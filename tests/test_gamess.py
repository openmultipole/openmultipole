"""Reading CAMM from GAMESS-US output files."""
from pathlib import Path

import numpy as np
import pytest
from pyscf import gto, scf

import openmultipoles as om

DATA = Path(__file__).parent / 'gamess'


@pytest.mark.parametrize('name', ['akceptor.out', 'donor.out'])
def test_equal_to_pyscf(name):
    """HF/aug-cc-pVDZ CAMM of the two programs; the additive moments in the output have to be converted."""
    with pytest.warns(UserWarning, match='additive moments'):
        A = om.read_gamess(DATA / name)
    mol = gto.M(atom=list(zip(A.symbols, A.origins)), unit='B', basis='aug-cc-pvdz', verbose=0)
    ref = om.camm_dmtp(mol, scf.RHF(mol).run(conv_tol=1e-11).make_rdm1(), kmax=4)
    for n in ref.idx:
        np.testing.assert_allclose(A.component(n), ref.component(n), atol=3e-5)


def test_hf_and_mp2():
    """An MP2 calculation: the dipoles (debye) printed for the two densities."""
    file = DATA / 'uracyl-camm.out'
    sets = om.read_gamess(file, index=None)
    assert len(sets) == 2 and all(A.kmax == 9 and A.nsites == 12 for A in sets)
    np.testing.assert_array_equal(om.read_gamess(file).M, sets[1].M)
    np.testing.assert_array_equal(om.read_gamess(file, index=0).M, sets[0].M)
    dipole = sets[1].molecular_moments().M[0]
    np.testing.assert_allclose([dipole[sets[1].idx.index(n)] * 2.541746 for n in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]],
                               [-3.923479, -0.083154, 0.987573], atol=1e-3)


def test_bond_midpoints():
    A = om.read_gamess(DATA / 'uracyl-camm.b1.out')
    assert (A.nsites, len(A.structure), len(A.symbols)) == (24, 12, 12)
    np.testing.assert_allclose(A.origins[12], (A.origins[0] + A.origins[1]) / 2, atol=1e-4)


def test_coordinates_of_the_moments(tmp_path):
    """If the geometry was printed only at the beginning and has changed, that of the moments is used."""
    lines = (DATA / 'uracyl-camm.out').read_text().splitlines(keepends=True)
    row = next(i for i, line in enumerate(lines) if line.split()[:3] == ['ATOM', 'ATOMIC', 'COORDINATES']) + 2
    words = lines[row].split()
    lines[row] = ' '.join(words[:2] + ['1.0'] + words[3:]) + '\n'
    path = tmp_path / 'changed.out'
    path.write_text(''.join(lines))
    np.testing.assert_allclose(om.read_gamess(path).origins, om.read_gamess(DATA / 'uracyl-camm.out').origins,
                               atol=1e-4)


def test_no_moments(tmp_path):
    path = tmp_path / 'other.out'
    path.write_text('EXECUTION OF GAMESS TERMINATED NORMALLY\n')
    with pytest.raises(ValueError, match='no CAMM found'):
        om.read_gamess(path)


@pytest.mark.filterwarnings('ignore:.*additive moments')
def test_molecular_quadrupole():
    """The traceless quadrupole (buckingham) printed about the centre of mass."""
    A = om.read_gamess(DATA / 'akceptor.out')
    mol = A.molecular_moments([0, 0.064430, -0.105057])
    xx, yy, zz, xy, xz, yz = [mol.component(n)[0] for n in [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1),
                                                            (0, 1, 1)]]
    q = [xx - (yy + zz) / 2, yy - (xx + zz) / 2, zz - (xx + yy) / 2, 1.5 * xy, 1.5 * xz, 1.5 * yz]
    np.testing.assert_allclose(np.array(q) * 1.345034, [2.561659, -1.796560, -0.765099, 0, 0, -1.013948], atol=3e-5)


def test_energies_of_pymolecule():
    """Values obtained with the Fortran code of pymolecule."""
    A = om.read_gamess(DATA / 'uracyl-camm.out')
    B = A.translated([0, 0, 12])
    assert om.interaction(A, B, lmax=4).sum() == pytest.approx(0.012054334474677, rel=1e-10)
    assert om.interaction(A, B, lmax=9).sum() == pytest.approx(0.011501912964272, rel=1e-10)
