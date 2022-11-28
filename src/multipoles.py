from numpy import float, array, cos, identity, ones, shape, sin, sum, zeros, int16

from .__def__ import Newton, NCAMMS, atomicmass, hartree2kcal
from pymolecule import coor
from pymolecule import PyMolecule
from .ioxml import loadXML, saveXML
from .iogamess import loadGAMESS
from .iopycamm import loadPYCAMM, savePYCAMM

from . import fcoor
from . import fmultipoles


T0 = zeros((3,), float)
I = identity(3, float)


def rotateCAMM(CAMM, MAP, angle, axis=2):
  """
  Rotates CAMM indexed by the coordinate exponents in MAP by angle around axis.
  """  
  H = zeros(shape(CAMM), float)
  N = len(H)
  axis1 = (axis+1) % 3
  axis2 = (axis1+1) % 3
  for n in range(len(CAMM)):
    k = MAP[n][axis1]
    l = MAP[n][axis2]
    m = MAP[n][axis]
    for kk in range(k+1):
      kd = k-kk
      wspk = Newton[k][kk]
      for ll in range(l+1):
        ld = l-ll
        wsp = wspk*Newton[l][ll]
        kl = kd+ll
        if (kl != 0):
          wsp = wsp * (sin(-angle)**kl)
        kl = ld+kk
        if (kl != 0):
          wsp = wsp * (cos(angle)**kl)
        order = [0, 0, 0]
        order[axis1] = kk + ll
        order[axis2] = k+l-kk-ll
        order[axis] = m
        nn = MAP.index(order)
#        print k,l,m, order, nn, wsp
        H[n] = H[n] + wsp*CAMM[nn]
        wspk = -wspk
  return H

def CAMM2AMM(mol, center=None):
  CAMM = mol.CAMM
  MAP = mol.CAMMmap
  N = mol.N
  NM = len(MAP)
  if center == None:
    center = coor.COM(mol.coor, mol.nuclear)
  AMM = zeros(CAMM.shape, float)
  INTCOOR = - ones((NM,NM,NM),dtype=int16)
  for i in range(NM):
    INTCOOR [MAP[i][0]] [MAP[i][1]] [MAP[i][2]] = i
  for j in range(NM):
    Mx = MAP[j][0]
    My = MAP[j][1]
    Mz = MAP[j][2]
    for i in range(N):
      r = mol.coor[i] - center
      AMM[i,j] = CAMM[i,j]
      for k in range(Mx+1):
        for l in range(My+1):
          for m in range(Mz+1):
            if not (k==Mx and l==My and m==Mz):
              f = Newton[Mx][k]*Newton[My][l]*Newton[Mz][m]
              M = mol.CAMM[i,INTCOOR[k][l][m]]
              xyz = (r[0]**(Mx-k))*(r[1]**(My-l))*(r[2]**(Mz-m))
              AMM[i,j] += f*M*xyz
  return center, AMM

def AMM2CAMM(mol, center=None):
  AMM = mol.AMM
  MAP = mol.CAMMmap
  N = mol.N
  NM = len(MAP)
  if center == None:
    SM = sum([mol.coor[i]*atomicmass[int(mol.nuclear[i])] for i in range(N)])
    S0 = sum([atomicmass[int(mol.nuclear[i])] for i in range(N)])
    center = SM/S0
  CAMM = zeros(AMM.shape, float)
  INTCOOR = - ones((NM,NM,NM),dtype=int16)
  for i in range(NM):
    INTCOOR [MAP[i][0]] [MAP[i][1]] [MAP[i][2]] = i
  for j in range(NM):
    Mx = MAP[j][0]
    My = MAP[j][1]
    Mz = MAP[j][2]
    for i in range(N):
      r = mol.coor[i] - center
      CAMM[i,j] = AMM[i,j]
      for k in range(Mx+1):
        for l in range(My+1):
          for m in range(Mz+1):
            if not (k==Mx and l==My and m==Mz):
              f = Newton[Mx][k]*Newton[My][l]*Newton[Mz][m]
              M = mol.CAMM[i,INTCOOR[k][l][m]]
              xyz = (r[0]**(Mx-k))*(r[1]**(My-l))*(r[2]**(Mz-m))
              CAMM[i,j] -= f*M*xyz
  return center, CAMM

def AMM2MMM(mol):
  N = mol.N
  NM = len(mol.CAMMmap)
  NEW = []
  for i in range(NM):
    NEW.append(sum(mol.AMM[:,i]))
  MMM = array(NEW)
  return MMM
              
def energy(mol1, mol2, L=None, full=0):
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])), NCAMMS.index(len(mol2.CAMM[0])))
  N = NCAMMS[L]
  return fmultipoles.energy(mol1.coor, mol2.coor, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM], [M[:N] for M in mol2.CAMM], L, full)
  
def energy1D(mol1, mol2, L=None, full=0):
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])), NCAMMS.index(len(mol2.CAMM[0])))
  N = NCAMMS[L]
  return fmultipoles.energy1d(mol1.coor, mol2.coor, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM], [M[:N] for M in mol2.CAMM], L, full)

def energy2D(mol1, mol2, L=None, full=0):
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])), NCAMMS.index(len(mol2.CAMM[0])))
  N = NCAMMS[L]
  return fmultipoles.energy2d(mol1.coor, mol2.coor, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM], [M[:N] for M in mol2.CAMM], L, full)

def energy3D(mol1, mol2, L=None):
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])), NCAMMS.index(len(mol2.CAMM[0])))
  N = NCAMMS[L]
  return fmultipoles.energy3d(mol1.coor, mol2.coor, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM], [M[:N] for M in mol2.CAMM], L)

def energy4D(mol1, mol2, L=None):
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])), NCAMMS.index(len(mol2.CAMM[0])))
  N = NCAMMS[L]
  return fmultipoles.energy4d(mol1.coor, mol2.coor, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM], [M[:N] for M in mol2.CAMM], L)

def energymap(mol1, mol2, func, Ts, L):
  E = zeros((L+1,len(Ts)), float)
  for i in range(len(Ts)):
    T = Ts[i]
    mol1.translate(T)
    e = func(mol1,mol2, L)
    for j in range(L+1):
      E[j][i] = e[j]
    mol1.translate(-T)
  return E

class PyMultipoles(PyMolecule):
  """
  The camm class is derived from the Molecule class of PyMolecule. It is
  used to store CAMMs (Cumulative Atomic Multipole Moments), along with
  other data relevant to molecules.
  """
  
  def __init__(self, filename=None, filetype=None):
    if not hasattr(self, '__type__'):
      self.__type__ = 'PyMultipoles'
    if not hasattr(self, 'loadmap'):
      self.loadmap = {'PYCAMM':loadPYCAMM, 'XML':loadXML, 'GAMESS':loadGAMESS}
    if not hasattr(self, 'savemap'):
      self.savemap = {'PYCAMM':savePYCAMM, 'XML':saveXML}
    PyMolecule.__init__(self, filename=filename, filetype=filetype)

  def __update__(self):
    PyMolecule.__update__(self)
    if hasattr(self, 'AMM'):
      self.createAMM()
    if hasattr(self, 'MMM'):
      self.createMMM()

  def rotate(self, Ax, Ay, Az, P=[0.0,0.0,0.0]):
    A = fcoor.rotation(Ax,Ay,Az)
    P = array(P)
    self.translate(-P)
    self.coor = fcoor.rotate(self.coor, A)
    for i in range(self.N):
      self.CAMM[i] = rotateCAMM(self.CAMM[i], self.CAMMmap, angle=Ax, axis=0)
      self.CAMM[i] = rotateCAMM(self.CAMM[i], self.CAMMmap, angle=Ay, axis=1)
      self.CAMM[i] = rotateCAMM(self.CAMM[i], self.CAMMmap, angle=Az, axis=2)
    self.translate(P)
    self.__update__()
  
  def createCAMM(self, P=None):
    self.center, self.CAMM = AMM2CAMM(self, P)

  def createAMM(self, P=None):
    self.center, self.AMM = CAMM2AMM(self, P)
  
  def createMMM(self, P=None):
    if (not hasattr(self, 'AMM')) or (P and sum(P/self.center - 1.0) > 0.000001):
      self.createAMM(P)
    self.MMM = AMM2MMM(self)

              
if __name__ == '__main__':
  import time
  import timeit
  
  import energy, energymap
  from Numeric import sum

  print('\nPyMultipoles test script')
  print('Karol Langner, 2004')
  print('----------------------------\n')

  print('loading test molecules from PYCAMM files...')
  m1 = camm({'PYCAMM':'_chrom.out.short'})
  m2 = camm({'PYCAMM':'_strands.A.U.out.short'})

  N, tol = 10, 1.0E-09

#  print energy.energymax(m1,m2,3,10)

  L = 9
  E = energy.H2C*energy.energy1D(m1, m2, L)
  for i in range(L+1): print('Level %i energy: %.3f' %(i, sum(E[:i+1])))
 
  print('\nEnergy calculation benchmark')
  for l in range(L+1):
    t = time.time()
    for i in range(N): energy.energy(m1, m2, l)
    print('  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t))
  print('\nEnergy1D calculation benchmark')
#  for l in range(L+1):
#    t = time.time()
#    for i in range(N): energy.energy1D(m1, m2, l)
#    print '  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t)
#  print '\nEnergy2D calculation benchmark'
#  for l in range(L+1):
#    t = time.time()
#    for i in range(N): energy.energy2D(m1, m2, l)
#    print '  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t)

  print('\nTesting invariance with respect to translation')
  T = array([5.0, 5.0, 5.0])
  m1.translate(T); m2.translate(T)
  X = [abs(x) < tol for x in (energy.H2C*energy.energy1D(m1,m2,L)-E)/E]
  for i in range(L+1):
    if X[i]: print('  level', i, 'energy is invariant with respect to translation')
    else: print('  level', i, 'energy is NOT invariant with respect to translation')

  print('\nTesting invariance with respect to rotation')
  Ax, Ay, Az = Numeric.pi/3.0, Numeric.pi/3.0, Numeric.pi/3.0
  m1.rotate(Ax, Ay, Az); m1.updateCAMM()
  m2.rotate(Ax, Ay, Az); m2.updateCAMM()
  X = [abs(x) < tol for x in (energy.H2C*energy.energy1D(m1,m2,L)-E)/E]
  for i in range(L+1):
    if X[i]: print('  level', i, 'energy is invariant with respect to rotation')
    else: print('  level', i, 'energy is NOT invariant with respect to rotation')

#  print '\n8. Coordinate (Dipole moment) rotation.'
#  t = timeit.Timer('coor.rotate([[1.0,0.1,-10.01]], 1.0, 2.3, -4.52)', 'import coor')
#
#  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))
    
#  print '\n9. Quadrupole moment rotation.'
#  quad0 = '[[1.0,0.1,-10.01],[2.2,-0.2,18.18],[1.2,-0.4,0.003]]'
#  t = timeit.Timer('quad.rotate(['+quad0+'], fcoor.rotation(1.0, 2.3, -4.52))', 'import quad, fcoor')
#  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))

#  print '\n10. Octupole moment rotation.'
#  quad1 = '[[1.2,-0.2,-0.01],[2.1,-3.2,8.18],[.2,-1.4,0.03]]'
#  quad2 = '[[1.03,0.21,-7.01],[2.1,-0.24,1.184],[11.2,-0.2,1.0]]'
#  octup0 = '['+quad0+','+quad1+','+quad2+']'
#  t = timeit.Timer('octup.rotate(['+octup0+'], fcoor.rotation(1.0, 2.3, -4.52))', 'import octup, fcoor')
#  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))
  
#  print '\n11. Hexadecapole moment rotation.'
#  hexdec0 = '['+octup0+','+octup0+','+octup0+']'
#  t = timeit.Timer('hexdec.rotate(['+hexdec0+'], fcoor.rotation(1.0, 2.3, -4.52))', 'import hexdec, fcoor')
#  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))
  
#  print '\n12. Energy4 map generation.'
#  Ts = [Numeric.array([i*1.0, -i*2.0, i/10.]) for i in range(N)]
#  t = time.time()
#  E = energymap.energymap(m1, m2, energy.energy3, Ts)
#  print '   map with', N, 'points generated in %.3f seconds.' %(time.time()-t)
