"""Former name of openmultipoles, kept so that existing scripts (`import camm_pyscf as cp`) keep working.

`camm_pyscf` and its submodules are the same module objects as `openmultipoles` and its submodules."""
import importlib
import sys
import warnings

import openmultipoles

for _name in ('moments', 'interaction', 'excited', 'relativistic', 'dmtp', 'gamess', 'partition', 'esp'):
    sys.modules[f'{__name__}.{_name}'] = importlib.import_module(f'openmultipoles.{_name}')

warnings.warn('camm_pyscf has been renamed openmultipoles; use "import openmultipoles"', DeprecationWarning, stacklevel=2)
sys.modules[__name__] = openmultipoles
