try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""

import fenergy

#import camm # <-- used to compare with Pawel's routines


H2C = 627.499
B2A = 0.529177
A2B = 1.8897269
T0 = Numeric.zeros((3,), Numeric.Float)
I = Numeric.identity(3, Numeric.Float)

def energy0(mol1, mol2):
  return fenergy.energy0(mol1.coor, mol2.coor, mol1.q, mol2.q)*H2C

def energy1(mol1, mol2):
 return fenergy.energy1(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip)*H2C

def energy2(mol1, mol2):
  return fenergy.energy2(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip, mol1.TLquad, mol2.TLquad)*H2C

def energy3(mol1, mol2):
  return fenergy.energy3(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip, mol1.TLquad, mol2.TLquad, mol1.TLoctup, mol2.TLoctup)*H2C

energy = [energy0, energy1, energy2, energy3]

# wrappers for Pawel's routine
"""
def energ0(mol1, mol2):
  return camm.energ0(mol1.coor, mol2.coor, mol1.q, mol2.q, I,I,T0,T0)*H2C

def energ1(mol1, mol2):
  return camm.energ1(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip, I,I,T0,T0)*H2C

def energ2(mol1, mol2):
  return camm.energ2(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip, mol1.TLquad, mol2.TLquad, I,I,T0,T0)*H2C

def energ3(mol1, mol2):
  return camm.energ3(mol1.coor, mol2.coor, mol1.q, mol2.q, mol1.dip, mol2.dip, mol1.TLquad, mol2.TLquad, mol1.TLoctup, mol2.TLoctup, I,I,T0,T0)*H2C
"""