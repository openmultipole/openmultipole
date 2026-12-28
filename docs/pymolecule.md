---
title: "Pymolecule tutorial"
author: "Paweł Kędzierski"
colorlinks: true
urlcolor: blue
margin-left: 1.5cm
margin-right: 1.5cm
margin-top: 1.5cm
margin-bottom: 2cm
---

This is the Python `pymolecule` module originally written by Karol M.
Langner under the supervision of Professor W. A. Sokalski, implementing the
calculations of molecular electrostatic potentials and fields
approximated by Cumulative Atomic Multipole Moments series expansion.
This module was used for several publications listed on the [CAMM
page](https://camm.pwr.edu.pl/CAMM). The source code is available from
git repository <https://bitbucket.org/mmqc/pymolecule/>.

# Installation

Requirements:

* Python 3.9+ (tested with 3.13)
* Installation requirements: meson-python, ninja, build, patchelf,
  a Fortran compiler (e.g. `gfortran`) and a C compiler, to build the
  extensions with `f2py`
* Runtime requirements: NumPy, SciPy, Biopython

The package is built with [meson-python](https://mesonbuild.com/meson-python/)
as defined in `pyproject.toml` and `meson.build`, and installs with `pip`.

The least problematic way may be using a separate virtual Python environment.
Note that this software was not tested on Windows or Mac OS. The following
examples assume use of Linux and bash shell. On Windows, you may use [Windows
Subsystem for Linux](https://learn.microsoft.com/en-us/windows/wsl/install).

```sh
python -m venv ~/py-camm
source ~/py-camm/bin/activate      
python -m pip install meson-python ninja build patchelf numpy scipy biopython
git clone https://bitbucket.org/mmqc/pymolecule
cd pymolecule
make install
```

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

According to the above instruction, the library is installed within the virtual
environment only. Thus for any of the following code examples to work, this
environment must be first activated in the current shell session:

```bash
source ~/py-camm/bin/activate      
```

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
charge-quadrupole contribution and so on. Be careful not to request
higher L than the highest rank of moments available in GAMESS output
files or the calculation will crash. The expansion is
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

<!--
vim: spelllang=en:et:ts=4
-->
