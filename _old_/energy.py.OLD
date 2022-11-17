try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""

import fenergy
import fenergy2

H2C = 627.499
B2A = 0.529177
A2B = 1.8897269
T0 = Numeric.zeros((3,), Numeric.Float)
I = Numeric.identity(3, Numeric.Float)

NCAMMS = (1,3,6 ,10,15,21,28, 36, 45, 55, 66)
NCAMM =  (1,4,10,20,35,56,84,120,165,220,286)

def energy(m1,m2,L=None):
  if L == None:
    L = min(m1.NCAMM, m2.NCAMM)
  N = NCAMM[L]
  return fenergy2.energy(m1.coor, m2.coor, m1.CAMMmap[:N], [M[:N] for M in m1.CAMM], [M[:N] for M in m2.CAMM], L)

def energy1D(m1,m2,L=None):
  if L == None:
    L = min(m1.NCAMM, m2.NCAMM)
  N = NCAMM[L]
  return fenergy2.energy1d(m1.coor, m2.coor, m1.CAMMmap[:N], [M[:N] for M in m1.CAMM], [M[:N] for M in m2.CAMM], L)

def energy2D(m1,m2,L=None):
  if L == None:
    L = min(m1.NCAMM, m2.NCAMM)
  N = NCAMM[L]
  return fenergy2.energy2d(m1.coor, m2.coor, m1.CAMMmap[:N], [M[:N] for M in m1.CAMM], [M[:N] for M in m2.CAMM], L)

def energy3D(m1,m2,L=None):
  if L == None:
    L = min(m1.NCAMM, m2.NCAMM)
  N = NCAMM[L]
  return fenergy2.energy3d(m1.coor, m2.coor, m1.CAMMmap[:N], [M[:N] for M in m1.CAMM], [M[:N] for M in m2.CAMM], L)

def energy4D(m1,m2,L=None):
  if L == None:
    L = min(m1.NCAMM, m2.NCAMM)
  N = NCAMM[L]
  return fenergy2.energy4d(m1.coor, m2.coor, m1.CAMMmap[:N], [M[:N] for M in m1.CAMM], [M[:N] for M in m2.CAMM], L)
