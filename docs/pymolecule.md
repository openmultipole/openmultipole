# pymolecule

The Python `pymolecule` module was originally written by Karol M.
Langner under the supervision of Professor W. A. Sokalski, implementing the
calculations of molecular electrostatic potentials and fields
approximated by Cumulative Atomic Multipole Moments series expansion.
The electric field and potential were added by Wiktor Beker, and the module
was maintained by Paweł Kędzierski. It was used for several publications listed on the [CAMM
page](https://camm.pwr.edu.pl/CAMM).

It is now a part of this library and reads the CAMM calculated with GAMESS-US.
Scripts written for the separate `pymolecule` package work without changes if they use
the interface described below; reading PDB files, fitting planes and the command line were left out.
The Fortran code was replaced by `camm_pyscf`, so no compiler is needed.
The previous source code with its history is at
<https://bitbucket.org/mmqc/pymolecule/>.

# Calculation of CAMM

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
converted to CAMM when read, with a warning. (The separate `pymolecule` package used them as if
they were CAMM, which gave wrong energies.)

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

# Library usage

In new scripts, read the moments with `camm_pyscf`:

```python
import camm_pyscf as cp
A = cp.read_gamess("mol1.out")
B = cp.read_gamess("mol2.out")
print(cp.interaction(A, B, lmax=3)) # a.u., resolved by L
```

The rest of this page describes the interface of the original `pymolecule`, which is kept for existing scripts.

The software provides Python libraries (aka modules) and its use requires
a Python script. To calculate the interaction energy between two molecules
represented by CAMM distribution, one may use these instructions at minimum,
provided the CAMM moments of the two interacting molecules are in the GAMESS-US
output files "`mol1.out`" and "`mol2.out`":

```python
from pymolecule import multipoles
mol1 = multipoles.PyMultipoles("mol1.out", "GAMESS")
mol2 = multipoles.PyMultipoles("mol2.out", "GAMESS")
print(multipoles.energy(mol1, mol2, L = 3) * 2625.5) # a.u to kJ/mole
```

The argument "`L = 3`" defines the truncation of the CAMM expansion;
`L=0` only evaluates charge-charge interactions, `L=1` adds
charge-dipole contribution, `L=2` adds dipole-dipole and
charge-quadrupole contribution and so on. L cannot be higher than the highest rank of
moments available in the GAMESS output files. The expansion is
exponent-truncated by default. If you need moment-truncated calculation,
add the argument "`full=1`" to the call of the function `multipoles.energy`.

Should the molecules be translated and/or rotated prior to calculations,
the objects `mol1` and `mol2` implement methods `translate` and `rotate`:

```python
import numpy as np
# Rotate around Z by 30 degrees, origin at [1, 0, 0]
mol2.rotate(0, 0, np.radians(30), [1, 0, 0])
# Translate by [3, 2, 1]
mol2.translate([3, 2, 1])
```

The coordinates are in bohr. The method `dmtp` gives the moments as a `DMTP` object of
`camm_pyscf`, which can be combined with moments calculated with PySCF:

```python
import camm_pyscf as cp
print(cp.interaction(mol1.dmtp(), mol2.dmtp(), lmax=3)) # resolved by L
```

Here is a full script intended for non-programming users, with options and
help:

```python
#!/usr/bin/env python
'''
Calculate CAMM approximation of intermolecular interaction energy
between two molecules using GAMESS output files.
'''
import os, sys
import argparse

argparser = argparse.ArgumentParser(description=__doc__,
            formatter_class=argparse.RawDescriptionHelpFormatter)
argparser.add_argument('-r', '--rank', type = int, default = 0,
    help = "Rank (k+l+m) at which to truncate the CAMM expansion: "
           "0: charge-charge, 1: charge-dipole, etc. Defaults to 0." )
argparser.add_argument('-u', '--unit', type = str,
    choices = ["kcal", "kJ", "Eh"], default = "Eh",
    help = "Units of energy: kcal/mole, kJ/mole or Hartree" )
argparser.add_argument("mol1", metavar='mol1.out',
    help = "GAMESS output file with CAMM moments for first molecule" )
argparser.add_argument("mol2", metavar='mol2.out',
    help = "GAMESS output file with CAMM moments for second molecule" )
args = argparser.parse_args()

precision = 3
factor = 1.0
if args.unit == "kcal":
    unit = "kcal/mole"
    factor = 627.5095
elif args.unit == "kJ":
    unit = "kJ/mole"
    factor = 2625.5
else:
    unit = "Hartree"
    precision = 6

# Load the module
try:
    from pymolecule import multipoles
except ImportError:
    sys.exit("The pymolecule module is not available.")

# Second argument is the file format
mol1 = multipoles.PyMultipoles( args.mol1, 'GAMESS')
mol2 = multipoles.PyMultipoles( args.mol2, 'GAMESS')

# Calculate the interaction energy
intE = multipoles.energy(mol1, mol2, L = args.rank) * factor
print(f'CAMM(L={args.rank}) interaction energy: {intE:.{precision}f} [{unit}]') 
```

Assuming the above was saved as "`Eint.py`" and the execution permission
was added with "`chmod +x Eint.py`", this shell command will run
calculation of interaction energy in kJ/mole between molecules in
"`A.out`" and "`B.out`" up to rank 4 (including hexadecapole moments):

```bash
./Eint.py -r 4 -u kJ A.out B.out
```
