"""Electrostatic interaction energies and potentials: multipole (CAMM) and exact.

Multipole interaction of two sets of sites.  For a charge distribution described by Cartesian moments M^a_n
about the sites a in A and M^b_m about the sites b in B, the Taylor expansion of 1/|R_ab + r_b - r_a| gives

    E = sum_{a,b} sum_{n,m} (-1)^|n| / (n! m!)  M^a_n M^b_m  d^{n+m}(1/R)|_{R = R_b - R_a}.

Terms with |n| + |m| = L decay as R^-(L+1); multipole_energy() returns them separately, so that the energy
truncated after R^-(L+1) is the cumulative sum up to L.  With moments up to rank k on both sides the expansion is
complete up to L = k, i.e. up to R^-(k+1), and contains all terms up to R^-5 for k = 4 (the default of camm()).
Non-traceless Cartesian moments can be used directly, since their trace parts couple to Laplacians of 1/R, which
vanish for R != 0.

The exact electrostatic energy of two charge distributions (nuclei + electrons, no multipole expansion) is
computed from the monomer density matrices with four-centre integrals; with Hartree-Fock monomer densities it is
the first-order electrostatic energy E(10)_elst of symmetry-adapted perturbation theory.
"""
from functools import lru_cache

import numpy as np
import sympy as sp
from pyscf.scf import jk

from .moments import all_indices, factorial3


@lru_cache(maxsize=None)
def _derivatives_of_inverse_distance(lmax):
    """Callables for d^n (1/R) / dx^nx dy^ny dz^nz, |n| <= lmax (generated once with sympy and cached)."""
    x, y, z = sp.symbols('x y z', real=True)
    inv_r = 1 / sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    return {n: sp.lambdify((x, y, z), sp.diff(inv_r, x, n[0], y, n[1], z, n[2]), 'numpy')
            for n in all_indices(lmax)}


def multipole_energy(coords_a, MA, idx_a, coords_b, MB, idx_b, lmax=None, exclude=None):
    """Interaction energy of two sets of atomic moments, resolved by the total rank L.

    Parameters
    ----------
    coords_a, coords_b : (nA, 3), (nB, 3) arrays, site coordinates (bohr)
    MA, MB : moment arrays (n_sites, ncomp) as returned by camm(); idx_a, idx_b their column labels
    lmax : highest total rank L kept (default: the sum of the highest ranks of A and B)
    exclude : optional boolean (nA, nB) mask of site pairs to be skipped

    Returns
    -------
    E : array (lmax + 1,), E[L] ~ R^-(L+1) (hartree).  np.cumsum(E) gives the energy truncated after each order.
    """
    k_a = max(sum(n) for n in idx_a)
    k_b = max(sum(m) for m in idx_b)
    lmax = k_a + k_b if lmax is None else lmax
    deriv = _derivatives_of_inverse_distance(lmax)
    disp = np.asarray(coords_b)[None, :, :] - np.asarray(coords_a)[:, None, :]     # R_b - R_a, (nA, nB, 3)
    x, y, z = disp[..., 0], disp[..., 1], disp[..., 2]
    dval = {s: deriv[s](x, y, z) * np.ones(x.shape) for s in all_indices(lmax)}
    weight = np.ones(x.shape) if exclude is None else (~np.asarray(exclude)).astype(float)
    E = np.zeros(lmax + 1)
    for a, n in enumerate(idx_a):
        for b, m in enumerate(idx_b):
            L = sum(n) + sum(m)
            if L > lmax:
                continue
            s = (n[0] + m[0], n[1] + m[1], n[2] + m[2])
            prefactor = (-1) ** sum(n) / (factorial3(n) * factorial3(m))
            E[L] += prefactor * np.einsum('i,j,ij,ij->', MA[:, a], MB[:, b], dval[s], weight)
    return E


def _inverse_distance_derivatives(disp, lmax):
    """d^n (1/R) at the vectors disp (..., 3) for all |n| <= lmax, by the recursion used for Hermite Coulomb
    integrals (no symbolic expressions, so that high ranks need no set-up time).  Returns a dict {n: array}."""
    r2 = np.sum(disp ** 2, axis=-1)
    V = {((0, 0, 0), 0): 1 / np.sqrt(r2)}
    for t in range(1, lmax + 1):
        V[(0, 0, 0), t] = -(2 * t - 1) / r2 * V[(0, 0, 0), t - 1]
    for n in all_indices(lmax)[1:]:
        i = next(i for i in range(3) if n[i])
        lower, lowest = list(n), list(n)
        lower[i] -= 1
        lowest[i] -= 2
        for t in range(lmax - sum(n) + 1):
            V[n, t] = disp[..., i] * V[tuple(lower), t + 1]
            if n[i] > 1:
                V[n, t] = V[n, t] + (n[i] - 1) * V[tuple(lowest), t + 1]
    return {n: V[n, 0] for n in all_indices(lmax)}


def multipole_energy_pairs(coords_a, MA, idx_a, coords_b, MB, idx_b, lmax=None):
    """Interaction energy resolved by pairs of sites and by the ranks of both moments.

    Parameters as in multipole_energy().  Returns an array E[a, b, k_a, k_b] (hartree); terms with
    k_a + k_b > lmax are zero.  E.sum() is the total energy."""
    disp = np.asarray(coords_b, float)[None, :, :] - np.asarray(coords_a, float)[:, None, :]
    rank_a, rank_b = np.sum(idx_a, axis=1), np.sum(idx_b, axis=1)
    lmax = rank_a.max() + rank_b.max() if lmax is None else lmax
    dval = _inverse_distance_derivatives(disp, lmax)
    MA = np.asarray(MA) * (-1.0) ** rank_a / [factorial3(n) for n in idx_a]
    MB = np.asarray(MB) / [factorial3(m) for m in idx_b]
    E = np.zeros(disp.shape[:2] + (rank_a.max() + 1, rank_b.max() + 1))
    for a, n in enumerate(idx_a):
        for k in sorted({k for k in rank_b if k <= lmax - rank_a[a]}):
            cols = np.flatnonzero(rank_b == k)
            T = np.array([dval[n[0] + idx_b[b][0], n[1] + idx_b[b][1], n[2] + idx_b[b][2]] for b in cols])
            E[:, :, rank_a[a], k] += MA[:, a, None] * np.einsum('bij,jb->ij', T, MB[:, cols])
    return E


def multipole_potential(coords, M, idx, points, lmax=None):
    """Electrostatic potential of a set of atomic moments at `points` (bohr), resolved by rank.

    Returns an array (lmax + 1, npoints); np.cumsum(..., axis=0)[-1] is the potential including all ranks.
    The potential of the moments is the interaction energy with a unit point charge at each point.
    """
    points = np.atleast_2d(points)
    unit = [(0, 0, 0)]
    kmax = max(sum(n) for n in idx)
    lmax = kmax if lmax is None else lmax
    out = np.zeros((lmax + 1, len(points)))
    for p, point in enumerate(points):
        out[:, p] = multipole_energy(coords, M, idx, point[None], np.ones((1, 1)), unit, lmax=lmax)
    return out


def multipole_field(coords, M, idx, points, lmax=None):
    """Electric field of a set of atomic moments at `points` (bohr), resolved by rank.

    Returns an array (lmax + 1, npoints, 3) in atomic units; its sum over the first axis is the field including
    all ranks.  A component of the field is minus the interaction energy with a unit dipole along that axis."""
    points = np.atleast_2d(points)
    rank = np.sum(idx, axis=1)
    lmax = rank.max() if lmax is None else lmax
    cols = np.flatnonzero(rank <= lmax)
    M, idx = np.asarray(M)[:, cols], [idx[c] for c in cols]
    out = np.zeros((lmax + 1, len(points), 3))
    for i, axis in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
        E = multipole_energy_pairs(coords, M, idx, points, np.ones((len(points), 1)), [axis])
        out[:E.shape[2], :, i] = -E[:, :, :, 1].sum(axis=0).T
    return out


def electrostatic_potential(mol, dm, points, nuclear=True):
    """Exact electrostatic potential of a molecule at `points` (bohr): nuclei + electrons, or with
    nuclear=False only the density dm (e.g. a transition density)."""
    points = np.atleast_2d(points)
    rho_part = -np.einsum('gij,ij->g', mol.intor('int1e_grids', grids=points), dm)
    if not nuclear:
        return rho_part
    r, z = mol.atom_coords(), mol.atom_charges()
    nuc = np.sum(z[None] / np.linalg.norm(points[:, None] - r[None], axis=2), axis=1)
    return nuc + rho_part


def exact_elst(mol_a, dm_a, mol_b, dm_b):
    """Exact Coulomb interaction energy of two monomer charge distributions (nuclei + electrons).

        E = E_nn + Tr P_A V_B + Tr P_B V_A + J(P_A, P_B),

    V_X being the attraction by the nuclei of X.  The monomers may be given in different basis sets (e.g. each in
    its own monomer basis).  Returns a dict with the total energy and its components (hartree).
    """
    za, zb = mol_a.atom_charges(), mol_b.atom_charges()
    ra, rb = mol_a.atom_coords(), mol_b.atom_coords()
    e_nn = np.sum(za[:, None] * zb[None, :] / np.linalg.norm(ra[:, None] - rb[None], axis=2))

    def nuclear_attraction(mol, centres, charges):
        v = np.zeros((mol.nao, mol.nao))
        for r, z in zip(centres, charges):
            if z == 0:                                   # ghost atoms
                continue
            with mol.with_rinv_origin(r):
                v -= z * mol.intor('int1e_rinv')
        return v

    e_a = np.einsum('rs,rs->', dm_a, nuclear_attraction(mol_a, rb, zb))   # electrons of A, nuclei of B
    e_b = np.einsum('rs,rs->', dm_b, nuclear_attraction(mol_b, ra, za))   # electrons of B, nuclei of A
    j_ab = jk.get_jk((mol_a, mol_a, mol_b, mol_b), dm_a, scripts='ijkl,ji->kl', intor='int2e', aosym='s1')
    e_ee = np.einsum('kl,kl->', j_ab, dm_b)
    return dict(total=e_nn + e_a + e_b + e_ee, nn=e_nn, eA_nB=e_a, eB_nA=e_b, ee=e_ee)
