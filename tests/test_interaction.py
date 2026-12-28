"""Multipole energies converge to the exact electrostatic energy at long range."""
import numpy as np
from pyscf import gto, dft
import openmultipoles as om
from conftest import WATER


def _pair(shift):
    a = gto.M(atom=WATER, basis='def2-svp', verbose=0)
    b = gto.M(atom=WATER, basis='def2-svp', verbose=0).set_geom_(a.atom_coords() + [0, 0, shift], unit='bohr')
    dms = [dft.RKS(m, xc='pbe0').run(conv_tol=1e-11).make_rdm1() for m in (a, b)]
    return a, b, dms


def test_exact_vs_multipole_long_range():
    a, b, (da, db) = _pair(15.0)
    exact = om.exact_elst(a, da, b, db)
    assert abs(exact['total'] - om.exact_elst(b, db, a, da)['total']) < 1e-12      # symmetric
    MA, idx = om.camm(a, da)
    MB, _ = om.camm(b, db)
    E = om.multipole_energy(a.atom_coords(), MA, idx, b.atom_coords(), MB, idx, lmax=4)
    assert abs(np.cumsum(E)[-1] - exact['total']) < 2e-7             # R = 15 bohr, complete to R^-5


def test_potential(water):
    mol, dm = water
    M, idx = om.camm(mol, dm)
    P = np.array([[0.0, 0.0, 12.0], [9.0, 4.0, -3.0]])
    exact = om.electrostatic_potential(mol, dm, P)
    multi = np.cumsum(om.multipole_potential(mol.atom_coords(), M, idx, P), axis=0)[-1]
    assert np.allclose(exact, multi, atol=1e-6)


def test_energy_pairs():
    """Pair-resolved energies add up to those of multipole_energy, for sets of different ranks."""
    rng = np.random.default_rng(2)
    ra, rb = rng.normal(size=(3, 3)), rng.normal(size=(2, 3)) + [0, 0, 9]
    ia, ib = om.all_indices(3), om.all_indices(2)
    Ma, Mb = rng.normal(size=(3, len(ia))), rng.normal(size=(2, len(ib)))
    for lmax in (None, 3):
        E = om.multipole_energy_pairs(ra, Ma, ia, rb, Mb, ib, lmax=lmax)
        assert E.shape == (3, 2, 4, 3)
        ref = om.multipole_energy(ra, Ma, ia, rb, Mb, ib, lmax=lmax)
        by_order = [sum(E[:, :, k, L - k].sum() for k in range(4) if 0 <= L - k < 3) for L in range(len(ref))]
        np.testing.assert_allclose(by_order, ref, rtol=1e-10)


def test_field_is_minus_gradient_of_potential():
    rng = np.random.default_rng(3)
    A = om.DistributedMultipoles(rng.normal(size=(3, 3)), rng.normal(size=(3, 20)))
    points, h = np.array([[1.0, 2.0, 9.0], [-7.0, 0.5, 3.0]]), 1e-3
    for lmax in (None, 1):
        F = A.field(points, lmax)
        grad = [(A.potential(points + d, lmax) - A.potential(points - d, lmax)) / (2 * h) for d in h * np.eye(3)]
        np.testing.assert_allclose(F, -np.moveaxis(grad, 0, -1), atol=1e-8)
