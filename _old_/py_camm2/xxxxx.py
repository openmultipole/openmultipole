import pycamm
import energies
import transform

import Numeric

a = pycamm.CAMM('test-dimer1-b0.pycamm')
b = pycamm.CAMM('test-dimer1-b0.pycamm')

transform.TranslateMol(a,Numeric.array([2.0,2.0,2.0]))

for i in range(4):
  print energies.energy(i)(a,b)

rot = transform.rotation(60.,30.,45.)
transform.RotateMol(a,rot)
transform.RotateMol(b,rot)

for i in range(4):
  print energies.energy(i)(a,b)
