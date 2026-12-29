"""CAMM from GAMESS-US output files (the former pymolecule workflow).

1. Water dimer (HF/aug-cc-pVDZ, two monomer outputs in the dimer geometry): convergence of the multipole
   electrostatic energy with the total rank L, contributions of pairs of atoms, and a rigid scan of the
   acceptor along the O...O axis.
2. Potential and electric field of the acceptor at the hydrogen-bonded H atom of the donor.
3. Uracil (MP2/6-31G**, MP2PRP=.T.): the HF and relaxed MP2 moments printed in one output, molecular
   dipoles and the interaction energy of two molecules displaced along z.

No PySCF calculation is needed: everything below uses the moments read from the outputs. The input files are
in tests/gamess (see also docs/gamess.md, with the pymolecule equivalents of the functions used here).
Run:  python 06_gamess.py
"""
import warnings
from pathlib import Path

import numpy as np
import openmultipole as om

DATA = Path(__file__).resolve().parent.parent / 'tests' / 'gamess'
KCAL, DEBYE = om.HARTREE2KCAL, 2.541746

# ----------------------------------------------------------------------------------------- 1. water dimer
# These outputs were run with CUM=.FALSE. (additive moments about the centre of mass); read_gamess converts
# them to CAMM and warns about it.  With CUM=.TRUE. the CAMM are read directly.
with warnings.catch_warnings():
    warnings.simplefilter('ignore', UserWarning)
    donor = om.read_gamess(DATA / 'donor.out')              # pymolecule: PyMultipoles('donor.out', 'GAMESS')
    acceptor = om.read_gamess(DATA / 'akceptor.out')
print(donor)
print(acceptor)

E = om.interaction(donor, acceptor, lmax=9)                  # E[L] ~ R^-(L+1), hartree
print('\nwater dimer, multipole electrostatic energy (kcal/mol) up to total rank L')
for L, e in enumerate(np.cumsum(E)):
    print(f'  L <= {L}: {e * KCAL:9.4f}')

pairs = om.multipole_energy_pairs(donor.origins, donor.M, donor.idx, acceptor.origins, acceptor.M, acceptor.idx,
                                  lmax=4).sum(axis=(2, 3))  # E[a, b] summed over the ranks, L <= 4
print('\ncontributions of pairs of atoms, L <= 4 (kcal/mol); rows: donor, columns: acceptor')
print('      ' + ''.join(f'{s:>9s}' for s in acceptor.symbols))
for s, row in zip(donor.symbols, pairs):
    print(f'  {s:4s}' + ''.join(f'{e * KCAL:9.3f}' for e in row))

oo = acceptor.origins[0] - donor.origins[0]
u = oo / np.linalg.norm(oo)
shifts = [s * u for s in np.arange(-0.5, 2.01, 0.5) / om.dmtp.BOHR]  # bohr; from -0.5 to +2 A
scan = om.rigid_scan(donor, acceptor, shifts, lmax=4).sum(axis=1)
print('\nrigid scan of the acceptor along O...O, L <= 4')
for s, e in zip(shifts, scan):
    print(f'  R(O...O) = {np.linalg.norm(oo + s) * om.dmtp.BOHR:5.2f} A   E = {e * KCAL:8.3f} kcal/mol')

# ------------------------------------------------------------------- 2. potential and field of the acceptor
point = donor.origins[1:2]                                   # H atom of the donor pointing at the acceptor O
V = acceptor.potential(point, lmax=4).sum(axis=0)[0]         # pymolecule: potential(mol, point, L)
F = acceptor.field(point, lmax=4).sum(axis=0)[0]             # pymolecule: field(mol, point, L)
print(f'\nacceptor at the H-bonded H of the donor, L <= 4:  V = {V:.5f} a.u.,  '
      f'F = ({F[0]:.5f}, {F[1]:.5f}, {F[2]:.5f}) a.u.')

# ---------------------------------------------------------------------------------------------- 3. uracil
hf, mp2 = om.read_gamess(DATA / 'uracyl-camm.out', index=None)   # all sets; the default is the last (MP2)
print(f'\nuracil: {hf.nsites} atoms, moments up to rank {hf.kmax}')
for name, A in (('HF', hf), ('MP2', mp2)):
    mu = A.molecular_moments().M[0]                          # pymolecule: createMMM(P), here about the origin
    d = [mu[A.idx.index(n)] * DEBYE for n in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    print(f'  {name:3s} dipole moment (debye): ({d[0]:7.3f}, {d[1]:7.3f}, {d[2]:7.3f}), |mu| = {np.linalg.norm(d):.3f}')

print('\ntwo uracils, the second displaced by 12 bohr along z (kcal/mol)')
for name, A in (('HF', hf), ('MP2', mp2)):
    B = A.translated([0, 0, 12])                             # pymolecule: mol.translate(T), here a new object
    print(f'  {name:3s}  L <= 4: {om.interaction(A, B, lmax=4).sum() * KCAL:8.4f}'
          f'   L <= 9: {om.interaction(A, B, lmax=9).sum() * KCAL:8.4f}')
