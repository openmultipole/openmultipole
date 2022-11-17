PYMOLECULE = '/home/langner/karol/projects/intercalation/utils/pymolecule/'

import sys
import string

try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""
  
sys.path.append(PYMOLECULE)
import pymolecule
import readwrite
import coor, fcoor

import quad
import octup
import unpack


_N = ['#N', 'NUMBER OF CENTERS']
_name = ['#NAMES','#ELEMENTS']
_coor = ['#COORDINATES', 'COORDINATES']
_q = ['#CHARGES', 'CHARGES']
_dip = ['#DIPOLES', 'DIPOLES']
_quad = ['#QUADRUPOLES', 'QUADRUPOLES']
_octup = ['#OCTUPOLES', 'OCTUPOLES']
_hexdec = ['#HEXADECAPOLES', 'HEXADECAPOLES']
_TLquad = ['#TRACELESS QUADRUPOLES', 'TRACELESS QUADRUPOLES']
_TLoctup = ['#TRACELESS OCTUPOLES', 'TRACELESS OCTUPOLES']
_TLhexdec = ['#TRACELESS HEXADECAPOLES', 'TRACELESS HEXADECAPOLES']
_Mdip = ['#MOLECULAR DIPOLE', 'MOLECULAR DIPOLE']
_Mquad = ['#MOLECULAR QUADRUPOLE', 'MOLECULAR QUADRUPOLE']
_Moctup = ['#MOLECULAR OCTUPOLE', 'MOLECULAR OCTUPOLE']
_Mhexdec = ['#MOLECULAR HEXADECAPOLE', 'MOLECULAR HEXADECAPOLE']
_MTLquad = ['#TRACELESS MOLECULAR QUADRUPOLE', 'TRACELESS MOLECULAR QUADRUPOLE']
_MTLoctup = ['#TRACELESS MOLECULAR OCTUPOLE', 'TRACELESS MOLECULAR OCTUPOLE']
_MTLhexdec = ['#TRACELESS MOLECULAR HEXADECAPOLE', 'TRACELESS MOLECULAR HEXADECAPOLE']

coordmap = {'X':0, 'Y':1, 'Z':2}


def loadPYCAMM3(mol, file):
  """
  Syntax: loadPYCAMM(mol, file)
    Loads pyCAMM data into the molecule object mol from file.
  """
  f = open(file, 'r')
  line = ' '
  while line <> '':
    line = f.readline()
    l = line.strip().upper()
    if l in _N:
      mol.N = int(f.readline().strip())
    if l in _name:
      mol.elements = [f.readline().strip() for i in range(mol.N)]
    if l in _coor:
      mol.coor = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _q:
      mol.q = Numeric.array([float(f.readline().strip()) for i in range(mol.N)])
    if l in _dip:
      mol.dip = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _quad:
      mol.quad = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _octup:
      mol.octup = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _hexdec:
      mol.hexdec = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _TLquad:
      mol.TLquad = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _TLoctup:
      mol.TLoctup = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _TLhexdec:
      mol.TLhexdec = Numeric.array([[float(x) for x in f.readline().split()] for i in range(mol.N)])
    if l in _Mdip:
      mol.Mdip = Numeric.array([float(x) for x in f.readline().split()])
    if l in _Mquad:
      mol.Mquad = Numeric.array([float(x) for x in f.readline().split()])
    if l in _Moctup:
      mol.Moctup = Numeric.array([float(x) for x in f.readline().split()])
    if l in _Mhexdec:
      mol.Mhexdec = Numeric.array([float(x) for x in f.readline().split()])
    if l in _MTLquad:
      mol.MTLquad = Numeric.array([float(x) for x in f.readline().split()])
    if l in _MTLoctup:
      mol.MTLoctup = Numeric.array([float(x) for x in f.readline().split()])
    if l in _MTLhexdec:
      mol.MTLhexdec = Numeric.array([float(x) for x in f.readline().split()])
  f.close()
 
def loadPYCAMM(mol, file):
  """
  Syntax: loadPYCAMM(mol, file)
    Loads pyCAMM4 data into the molecule object mol from file.
    This is implemented in the new GAMESS version.
  """
  mol.DistanceUnit = 'BOHR'
  lines = open(file, 'r').readlines()
  for i in range(len(lines)):
    line = lines[i].strip().upper()
    if line in _N:
      mol.N = int(lines[i+1].strip())
    if line in _coor:
      mol.coor = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
      mol.elements = [lines[i+j+2].split()[0] for j in range(mol.N)]
    if line in _q:
      mol.q = Numeric.array([float(lines[i+j+1].split()[1]) for j in range(mol.N)])
    if line in _dip:
      mol.dip = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _quad:
      mol.quad = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _octup:
      mol.octup = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _hexdec:
       mol.hexdec = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _TLquad:
      mol.TLquad = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _TLoctup:
      mol.TLoctup = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
    if line in _TLhexdec:
      mol.TLhexdec = Numeric.array([[float(x) for x in lines[i+j+2].split()[1:]] for j in range(mol.N)])
                  
def savePYCAMM(mol, file):
  f = open(file, 'w')
  f.write('NUMBER OF CENTERS\n'+str(mol.N)+'\n')
  f.write('COORDINATES\n')
  f.write('%11s%14s%14s\n' %('X','Y','Z'))
  for i in range(mol.N):
    f.write('%2s%14.6e%14.6e%14.6e\n' %(mol.elements[i], mol.coor[i][0], mol.coor[i][1], mol.coor[i][2]))
  f.write('CHARGES\n')
  for i in range(mol.N):
    f.write('%2s%14.6e\n' %(mol.elements[i], mol.q[i]))
  f.write('DIPOLES\n')
  f.write('%11s%14s%14s\n' %('X', 'Y', 'Z'))
  for i in range(mol.N):
    f.write('%2s%14.6e%14.6e%14.6e\n' %(mol.elements[i], mol.dip[i][0], mol.dip[i][1], mol.dip[i][2]))
  f.write('QUADRUPOLES\n')
  f.write('%11s%14s%14s%14s%14s%14s\n' %('XX','YY','ZZ','XY','XZ','YZ'))
  for i in range(mol.N):
    f.write('%2s' %mol.elements[i])
    for j in range(6):
      f.write('%14.6e' %mol.quad[i][j])
    f.write('\n')
  f.write('TRACELESS QUADRUPOLES\n')
  f.write('%11s%14s%14s%14s%14s%14s\n' %('XX','YY','ZZ','XY','XZ','YZ'))
  for i in range(mol.N):
    f.write('%2s' %mol.elements[i])
    map(lambda j: f.write('%14.6e' %mol.TLquad[i][j]), range(6))
    f.write('\n')
  f.write('OCTPOLES\n')
  f.write('%11s' %'XXX')
  map(lambda i: f.write('%14s' %('YYY','ZZZ','XYY','XXY','XXZ','XZZ','YZZ','YYZ','XYZ')[i]), range(9))
  f.write('\n')
  for i in range(mol.N):
    f.write('%2s' %mol.elements[i])
    map(lambda j: f.write('%14.6e' %mol.octup[i][j]), range(10))
    f.write('\n')
  f.write('TRACELESS OCTUPOLES\n')
  f.write('%11s' %'XXX')
  map(lambda i: f.write('%14s' %('YYY','ZZZ','XYY','XXY','XXZ','XZZ','YZZ','YYZ','XYZ')[i]), range(9))
  f.write('\n')
  for i in range(mol.N):
    f.write('%2s' %mol.elements[i])
    map(lambda j: f.write('%14.6e' %mol.TLoctup[i][j]), range(10))
    f.write('\n')
  f.close()

  
class camm(pymolecule.molecule):
  """
  The camm class is derived the molecule class of pymolecule. It is used to store
  CAMMs (Cumulative Atomic Multipole Moments), along with other data
  relevant to molecules.
  """
  loadmap = { 'XYZ'      :  readwrite.loadXYZ,
              'NXYZ'     :  readwrite.loadNXYZ,
              'PYCAMM'   :  loadPYCAMM,
              'PYCAMM3'  :  loadPYCAMM3,
              'PYCAMM4'  :  loadPYCAMM          }
  savemap = { 'XYZ'      :  readwrite.saveXYZ,
              'NXYZ'     :  readwrite.saveNXYZ,
              'PYCAMM'   :  savePYCAMM,
              'PYCAMM4'  :  savePYCAMM          }
  rotmap =  { 'coor'     :  fcoor.rotate,
              'dip'      :  fcoor.rotate,
              'quad'     :  quad.rotate,
              'octup'    :  octup.rotate,
              'TLquad'   :  quad.rotate,
              'TLoctup'  :  octup.rotate        }

    
if __name__ == '__main__':
  import time
  import timeit
  
  import energy, energymap

  print '\nPyCAMM test script'
  print 'Karol Langner, 2004'
  print '----------------------------\n'
  
  print 'loading test molecules from PYCAMM files...'
  m1 = camm({'PYCAMM':'__test1.pycamm4'})
  m2 = camm({'PYCAMM':'__test2.pycamm4'})
  
  #unpack(m1.quad, ['XX','YY','ZZ','XY','XZ','YZ'])
  #unpack(m1.octup, ['XXX','YYY','ZZZ','XYY','XXY','XXZ','XZZ','YZZ','YYZ','XYZ'])
      
  E = Numeric.array([F(m1,m2) for F in energy.energy])
  N, tol = 1000, 1.0E-09
  
  print '\n1. Evaluation of 0th level energy.'
  t = time.time()
  for i in range(N): energy.energy0(m1, m2)
  print '  ',N,'evaluations in %.3f seconds.' %(time.time()-t)

  print '\n2. Evaluation of 1st level energy.'
  t = time.time()
  for i in range(N): energy.energy1(m1, m2)
  print '  ',N,'evaluations in %.3f seconds.' %(time.time()-t)
  
  print '\n3. Evaluation of 2nd level energy.'
  t = time.time()
  for i in range(N): energy.energy2(m1, m2)
  print '  ',N,'evaluations in %.3f seconds.' %(time.time()-t)
  
  print '\n4. Evaluation of 3rd level energy.'
  t = time.time()
  for i in range(N): energy.energy3(m1, m2)
  print '  ',N,'evaluations in %.3f seconds.' %(time.time()-t)
  
  print '\n5. Testing invariance with respect to translation.'
  T = Numeric.array([5.0, 5.0, 5.0])
  m1.translate(T); m2.translate(T)
  X = [abs(x) < tol for x in (Numeric.array([F(m1,m2) for F in energy.energy])-E)/E]
  for i in range(4):
    if X[i]: print '  level', i, 'energy is invariant with respect to translation'
    else: print '  level', i, 'energy is NOT invariant with respect to translation'

  print '\n6. Testing invariance with respect to rotation.'
  Ax, Ay, Az = Numeric.pi/3.0, Numeric.pi/3.0, Numeric.pi/3.0
  m1.rotate(Ax, Ay, Az); m2.rotate(Ax, Ay, Az)
  X = [abs(x) < tol for x in (Numeric.array([F(m1,m2) for F in energy.energy])-E)/E]
  for i in range(4):
    if X[i]: print '  level', i, 'energy is invariant with respect to rotation'
    else: print '  level', i, 'energy is NOT invariant with respect to rotation'

  print '\n7. Coordinate (Dipole moment) rotation.'
  t = timeit.Timer('coor.rotate([[1.0,0.1,-10.01]], 1.0, 2.3, -4.52)', 'import coor')
  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))
    
  print '\n8. Quadrupole moment rotation.'
  t = timeit.Timer('quad.rotate([[1.0,0.1,-10.01,2.2,-0.2,18.18]], fcoor.rotation(1.0, 2.3, -4.52))', 'import quad, fcoor')
  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))

  print '\n9. Octupole moment rotation.'
  t = timeit.Timer('octup.rotate([[1.0,0.1,-10.01,2.2,-0.2,18.18,-3.1,2.1,0.02,0.3]], fcoor.rotation(1.0, 2.3, -4.52))', 'import octup, fcoor')
  print '  ', N, 'rotations in %.3f seconds.' %min(t.repeat(10,N))
  
  print '\n10. Energy map generation.'
  Ts = [Numeric.array([i*1.0, -i*2.0, i/10.]) for i in range(N)]
  t = time.time()
  E = energymap.energymap(m1, m2, energy.energy3, Ts)
  print '   map with', N, 'points generated in %.3f seconds.' %(time.time()-t)
