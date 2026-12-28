"""Reading CAMM from GAMESS-US output files."""
from pathlib import Path

import numpy as np
import pytest
from pyscf import gto, scf

import camm_pyscf as cp

DATA = Path(__file__).parent / 'gamess'


@pytest.mark.parametrize('name', ['akceptor.out', 'donor.out'])
def test_equal_to_pyscf(name):
    """HF/aug-cc-pVDZ CAMM of the two programs; the additive moments in the output have to be converted."""
    with pytest.warns(UserWarning, match='additive moments'):
        A = cp.read_gamess(DATA / name)
    mol = gto.M(atom=list(zip(A.symbols, A.origins)), unit='B', basis='aug-cc-pvdz', verbose=0)
    ref = cp.camm_dmtp(mol, scf.RHF(mol).run(conv_tol=1e-11).make_rdm1(), kmax=4)
    for n in ref.idx:
        np.testing.assert_allclose(A.component(n), ref.component(n), atol=3e-5)


def test_hf_and_mp2():
    """An MP2 calculation: the dipoles (debye) printed for the two densities."""
    file = DATA / 'uracyl-camm.out'
    sets = cp.read_gamess(file, index=None)
    assert len(sets) == 2 and all(A.kmax == 9 and A.nsites == 12 for A in sets)
    np.testing.assert_array_equal(cp.read_gamess(file).M, sets[1].M)
    np.testing.assert_array_equal(cp.read_gamess(file, index=0).M, sets[0].M)
    dipole = sets[1].molecular_moments().M[0]
    np.testing.assert_allclose([dipole[sets[1].idx.index(n)] * 2.541746 for n in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]],
                               [-3.923479, -0.083154, 0.987573], atol=1e-3)


def test_bond_midpoints():
    A = cp.read_gamess(DATA / 'uracyl-camm.b1.out')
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
    np.testing.assert_allclose(cp.read_gamess(path).origins, cp.read_gamess(DATA / 'uracyl-camm.out').origins,
                               atol=1e-4)


def test_no_moments():
    with pytest.raises(ValueError, match='no CAMM found'):
        cp.read_gamess(DATA / 'h2o2-eds.out')
