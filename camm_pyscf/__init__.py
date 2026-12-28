"""Former name of openmultipole, kept so that existing scripts (`import camm_pyscf as cp`) keep working.

`camm_pyscf` and its submodules are the same module objects as `openmultipole` and its submodules."""
import importlib
import sys
import warnings

import openmultipole

for _name in ('moments', 'interaction', 'excited', 'relativistic', 'dmtp', 'gamess', 'partition', 'esp'):
    sys.modules[f'{__name__}.{_name}'] = importlib.import_module(f'openmultipole.{_name}')

warnings.warn('camm_pyscf has been renamed openmultipole; use "import openmultipole"', DeprecationWarning, stacklevel=2)
sys.modules[__name__] = openmultipole
