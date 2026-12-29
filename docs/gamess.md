# CAMM from GAMESS-US

`read_gamess` reads the moments from an output file of GAMESS-US and returns a `DistributedMultipoles`, which can be used in the same
way as the moments calculated with PySCF:

```python
import openmultipole as om

A = om.read_gamess('mol1.out')
B = om.read_gamess('mol2.out')
E = om.interaction(A, B, lmax=4)             # hartree, resolved by L
print(E.sum() * om.HARTREE2KCAL)
```

A complete example (water dimer and uracil, with the outputs in `tests/gamess`) is
[`examples/06_gamess.py`](../examples/06_gamess.py).

If the file has several sets of moments, the last one is read. For example, an MP2 calculation gives those of the HF
density (`index=0`) and of the relaxed MP2 density.

## Input for GAMESS-US

Calculation of CAMM is implemented in [GAMESS
US](https://www.msg.chem.iastate.edu/gamess/index.html) since October
2010. The input file must have the following group:

```tcl
 $ELMOM IAMM=n CUM=.TRUE. $END
```

where `n` is the order of the highest moment calculated, from 1 (dipoles)
up to 12. If you calculate correlated moments, then also request relaxed
density. For the MP2 method this is achieved with:

```tcl
 $MP2 MP2PRP=.T. $END
```

With `CUM=.FALSE.` GAMESS-US prints additive moments, all about one point. They are
converted to CAMM when read, with a warning.

A full input example for water molecule on MP2/aug-cc-pVDZ level, requesting
geometry optimization followed by calculation of CAMM moments up to rank 5:

```tcl
 $contrl runtyp=optimize coord=UNIQUE ISPHER=1 MPLEVL=2 $end
 $basis  GBASIS=ACCD $end
 $MP2 MP2PRP=.T. $END
 $ELMOM IAMM=5 CUM=.TRUE. $END
 $data
water CAMM, MP2/aug-cc-pVDZ
C1 1
 O    8.0   0.000  -0.069   0.0
 H    1.0   0.791   0.544   0.0
 H    1.0  -0.791   0.544   0.0
 $END
```

Note that GAMESS-US is rather picky about the format of its input file.
Make sure all lines which start with a `$` are prepended with a single
leading space (or they will be ignored). Do not use Tab characters. If
you prepare the input file on Windows, use a text editor which is able
to save the file in Unix format (like Notepad++).

## Scripts written for pymolecule

GAMESS-US outputs were formerly used with [pymolecule](https://bitbucket.org/mmqc/pymolecule), written by Karol M.
Langner under the supervision of Professor W. A. Sokalski, with the potential and field by Wiktor Beker, and
maintained by Paweł Kędzierski. Its history is a part of this repository. These are the corresponding functions; they
return new objects instead of changing the molecule.

| pymolecule | here |
|---|---|
| `mol = PyMultipoles("mol.out", "GAMESS")` | `mol = om.read_gamess("mol.out")` |
| `mol.coor`, `mol.CAMM`, `mol.CAMMmap` | `mol.origins`, `mol.M`, `mol.idx` |
| `mol.translate(T)` | `mol = mol.translated(T)` |
| `mol.rotate(Ax, Ay, Az, P)` | `mol = mol.rotated(rot, P)`, with `rot` below; without `P` the old centre was `[0, 0, 0]` |
| `energy(A, B, L)` | `om.interaction(A, B, lmax=L).sum()` |
| `energy1D(A, B, L)` | `om.interaction(A, B, lmax=L)` |
| `energy(A, B, L, full=1)` | `om.interaction(A.with_rank(L), B.with_rank(L)).sum()` |
| `energy2D`, `energy3D`, `energy4D` | sums of `om.multipole_energy_pairs` |
| `potential(mol, point, L)` | `mol.potential(point, lmax=L).sum()` |
| `field(mol, point, L)` | `mol.field(point, lmax=L).sum(axis=0)[0]` |
| `mol.createMMM(P)` | `mol.molecular_moments(P)`; the old default was the centre of mass |

```python
rot = om.rotation_matrix([0, 0, 1], Az) @ om.rotation_matrix([0, 1, 0], Ay) @ om.rotation_matrix([1, 0, 0], Ax)
```

The results are the same, except where pymolecule was wrong:

- additive moments (`CUM=.FALSE.`) were used as if they were cumulative, which gave wrong energies;
- the centre of mass was wrong, and with it the default molecular moments from quadrupoles up (for ions, from dipoles);
- `energy2D` in the default truncation and `energy1D` with `full=1`.
