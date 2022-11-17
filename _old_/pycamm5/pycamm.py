PYMOLECULE = '/home/langner/karol/projects/intercalation/utils/pymolecule/'
PYCAMM4PATH = '/home/langner/karol/projects/intercalation/utils/pycamm5/'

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


_N = ['#N', 'NUMBER OF CENTERS']
_name = ['#NAMES','#ELEMENTS']
_coor = ['#COORDINATES', 'COORDINATES']
_q = ['#CHARGES', 'CHARGES']
_dip = ['#DIPOLES', 'DIPOLES']
_quad = ['#QUADRUPOLES', 'QUADRUPOLES']
_octup = ['#OCTUPOLES', 'OCTUPOLES']
_hexdec = ['#HEXADECAPOLES', 'HEXADECAPOLES']
_ditre = ['#DITRENTAPOLES', 'DITRENTAPOLES']
_64 = ['#TETRAHEXANTAPOLES', 'TETRAHEXANTAPOLES', 'N_6']
_6 = _64
_7 = ['N_7']
_8 = ['N_8']
_9 = ['N_9']
_10 = ['N_10']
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
NCAMMS = (1,3,6 ,10,15,21,28, 36, 45, 55, 66)
NCAMM =  (1,4,10,20,35,56,84,120,165,220,286)

factorial = lambda n: n-1 + abs(n-1) and factorial(n-1)*long(n) or 1

def comb(items, n):
  if n==0: yield []
  else:
    for i in xrange(len(items)):
      for cc in comb(items[:i]+items[i+1:],n-1):
        yield [items[i]]+cc

def ucomb(items, n):
  if n==0: yield []
  else:
    for i in xrange(len(items)):
      for cc in ucomb(items[i+1:],n-1):
        yield [items[i]]+cc

def sel(items, n):
    if n==0: yield []
    else:
        for i in xrange(len(items)):
            for ss in sel(items, n-1):
                yield [items[i]]+ss

def permutations(items):
  p = comb(items, len(items))
  n = factorial(len(items))
  return [p.next() for i in range(n)]
    
def sym2coor(s):
  coormap = {'X':0, 'Y':1, 'Z':2}
  return [coormap[c] for c in s]

def coor2count(coor):
  C = []
  for c in coor:
    count = [0,0,0]
    for i in c:
      count[i] = count[i]+1
    C.append(count)
  return C

def coor2sym(coor):
  symmap = {0:'X', 1:'Y', 2:'Z'}
  return reduce(lambda s,i: s+symmap[i], coor, '')
  
def loadPYCAMM5(mol, file):
  """
  Syntax: loadPYCAMM5(mol, file)
    Loads pyCAMM5 data into the molecule object mol from file.
  """
  mol.DistanceUnit = 'BOHR'
  lines = open(file, 'r').readlines()
  for il in range(len(lines)):
    line = lines[il].strip().upper()
    if line in _N:
      mol.N = int(lines[il+1].strip())
      mol.CAMM = [[]]*mol.N
      mol.CAMMmap = []
    if line in _coor:
      rank = 1
      mol.coor = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      mol.elements = [lines[il+j+2].split()[0] for j in range(mol.N)]
#      mol.nucleus = [lines[i+j+2].split()[1] for j in range(mol.N)]
    if line in _q:
      mol.NCAMM = 0
      mol.q = Numeric.array([float(lines[il+j+1].split()[1]) for j in range(mol.N)])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + [mol.q[i]]
      mol.CAMMmap.extend([[0,0,0]])
    if line in _dip:
      mol.NCAMM = 1
      rank = 1
      mol.M1_map = []
      mol.dip = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(3):
        for p in permutations(coormap[j]):
          mol.dip[:,p[0]] = x[:,j]
        mol.M1_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _quad:
      mol.NCAMM = 2
      rank = 2
      mol.M2_map = []
      mol.quad = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(6):
        for p in permutations(coormap[j]):
          mol.quad[:,p[0],p[1]] = x[:,j]
        mol.M2_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _octup:
      mol.NCAMM = 3
      rank = 3
      mol.M3_map = []
      mol.octup = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(10):
        for p in permutations(coormap[j]):
          mol.octup[:,p[0],p[1],p[2]] = x[:,j]
        mol.M3_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _hexdec:
      mol.NCAMM = 4
      rank = 4
      mol.M4_map = []
      mol.hexdec = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(15):
        for p in permutations(coormap[j]):
          mol.hexdec[:,p[0],p[1],p[2],p[3]] = x[:,j]
        mol.M4_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _ditre:
      rank = 5
      mol.NCAMM = 5
      mol.M5_map = []
      mol.ditre = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(21):
        for p in permutations(coormap[j]):
          mol.ditre[:,p[0],p[1],p[2],p[3],p[4]] = x[:,j]
        mol.M5_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _64:
      rank = 6
      mol.NCAMM = 6
      mol.M6_map = []
      mol._64 = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(28):
        for p in permutations(coormap[j]):
          mol._64[:,p[0],p[1],p[2],p[3],p[4],p[5]] = x[:,j]
        mol.M6_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _7:
      rank = 7
      mol.NCAMM = 7
      mol.M7_map = []
#      mol._7 = Numeric.zeros((mol.N,)+(3,)*rank, Numeric.Float)
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(NCAMMS[rank]):
#        for p in permutations(coormap[j]):
#          mol._7[:,p[0],p[1],p[2],p[3],p[4],p[5],p[6]] = x[:,j]
        mol.M7_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _8:
      rank = 8
      mol.NCAMM = rank
      mol.M8_map = []
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(NCAMMS[rank]):
        mol.M8_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _9:
      rank = 9
      mol.NCAMM = rank
      mol.M9_map = []
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(NCAMMS[rank]):
        mol.M9_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
    if line in _10:
      rank = 10
      mol.NCAMM = rank
      mol.M10_map = []
      x = Numeric.array([[float(x) for x in lines[il+j+2].split()[1:]] for j in range(mol.N)])
      coormap = [sym2coor(sym) for sym in lines[il+1].strip().split()]
      for j in range(NCAMMS[rank]):
        mol.M10_map.append(coormap[j])
      for i in range(mol.N):
        mol.CAMM[i] = mol.CAMM[i] + x.tolist()[i]
      mol.CAMMmap.extend(coor2count(coormap))
  mol.CAMM = Numeric.array(mol.CAMM)

def savePYCAMM5(mol,file):
  f = open(file,'w')
  f.write('NUMBER OF CENTERS\n'+str(mol.N)+'\n')
  f.write('COORDINATES\n')
  f.write('%11s%14s%14s\n' %('X','Y','Z'))
  for i in range(mol.N):
    f.write('%2s%14.6e%14.6e%14.6e\n' %(mol.elements[i], mol.coor[i][0], mol.coor[i][1], mol.coor[i][2]))
  f.write('CHARGES\n')
  for i in range(mol.N):
    f.write('%2s%14.6e\n' %(mol.elements[i], mol.q[i]))
  f.write('DIPOLES\n')
  for i in range(len(mol.M1_map)):
    f.write('%14s' %coor2sym(mol.M1_map[i]))
  for i in range(mol.N):
    f.write('\n%2s' %mol.elements[i])
    for j in range(len(mol.M1_map)):
      p = mol.M1_map[j]
      f.write('%14.6e' %(mol.dip[i][p[0]])), 
  f.write('\nQUADRUPOLES\n')
  for i in range(len(mol.M2_map)):
    f.write('%14s' %coor2sym(mol.M2_map[i]))
  for i in range(mol.N):
    f.write('\n%2s' %mol.elements[i])
    for j in range(len(mol.M2_map)):
      p = mol.M2_map[j]
      f.write('%14.6e' %(mol.quad[i][p[0],p[1]])), 
  f.write('\nOCTUPOLES\n')
  for i in range(len(mol.M3_map)):
    f.write('%14s' %coor2sym(mol.M3_map[i]))
  for i in range(mol.N):
    f.write('\n%2s' %mol.elements[i])
    for j in range(len(mol.M3_map)):
      p = mol.M3_map[j]
      f.write('%14.6e' %(mol.octup[i][p[0],p[1],p[2]])), 
  f.write('\nHEXADECAPOLES\n')
  for i in range(len(mol.M4_map)):
    f.write('%14s' %coor2sym(mol.M4_map[i]))
  for i in range(mol.N):
    f.write('\n%2s' %mol.elements[i])
    for j in range(len(mol.M4_map)):
      p = mol.M4_map[j]
      f.write('%14.6e' %(mol.hexdec[i][p[0],p[1],p[2],p[3]])), 
  f.write('\nDITRENTAPOLES\n')
  for i in range(len(mol.M5_map)):
    f.write('%14s' %coor2sym(mol.M5_map[i]))
  for i in range(mol.N):
    f.write('\n%2s' %mol.elements[i])
    for j in range(len(mol.M5_map)):
      p = mol.M5_map[j]
      f.write('%14.6e' %(mol.ditre[i][p[0],p[1],p[2],p[3],p[4]])), 
  f.close()
  
def rotate(mults, rot):
  trot = Numeric.transpose(rot)
  H = []
  N = len(mults[0].shape)
  for mult in mults:
    a = mult
    a = Numeric.dot(a,rot)
    for i in range(N-1):
      a = Numeric.swapaxes(a, N-i-2, N-1)
      a = Numeric.dot(a,rot)
      a = Numeric.swapaxes(a, N-i-2, N-1)
    H.append(a)
  return Numeric.array(H)  
  
class camm(pymolecule.molecule):
  """
  The camm class is derived the molecule class of pymolecule. It is used to store
  CAMMs (Cumulative Atomic Multipole Moments), along with other data
  relevant to molecules.
  """
  
  loadmap = { 'XYZ'      :  readwrite.loadXYZ,
              'NXYZ'     :  readwrite.loadNXYZ,
              'PYCAMM'   :  loadPYCAMM5,
              'PYCAMM5'  :  loadPYCAMM5	        }
  savemap = { 'XYZ'      :  readwrite.saveXYZ,
              'NXYZ'     :  readwrite.saveNXYZ,
              'PYCAMM'   :  savePYCAMM5,
              'PYCAMM5'  :  savePYCAMM5          }
  rotmap =  { 'coor'     :  fcoor.rotate,
              'dip'      :  fcoor.rotate,
              'quad'     :  rotate,
              'octup'    :  rotate,
              'hexdec'   :  rotate,
              'ditre'    :  rotate,
              '_64'      :  rotate }
#	      '_7'       :  rotate     }

  def updateCAMM(self):
    self.CAMM = Numeric.zeros((self.N,NCAMM[self.NCAMM]), Numeric.Float)
    # CHARGES
    self.CAMM[:,0] = self.q[:]
    # DIPOLES
    for n in range(3):
      p = self.M1_map[n]
      self.CAMM[:,1+n] = self.dip[:,p[0]]
    # QUADRUPOLES
    for n in range(6):
      p = self.M2_map[n]
      self.CAMM[:,4+n] = self.quad[:,p[0],p[1]]
    # OCTUPOLES
    for n in range(10):
      p = self.M3_map[n]
      self.CAMM[:,10+n] = self.octup[:,p[0],p[1],p[2]]
    # HEXADECAPOLES
    for n in range(15):
      p = self.M4_map[n]
      self.CAMM[:,20+n] = self.hexdec[:,p[0],p[1],p[2],p[3]]
    # HEXADECAPOLES
    for n in range(21):
      p = self.M5_map[n]
      self.CAMM[:,35+n] = self.ditre[:,p[0],p[1],p[2],p[3],p[4]]
    # HEXADECAPOLES
    for n in range(28):
      p = self.M6_map[n]
      self.CAMM[:,56+n] = self._64[:,p[0],p[1],p[2],p[3],p[4],p[5]]
#    # _7
#    for n in range(36):
#      p = self.M7_map[n]
#      self.CAMM[:,84+n] = self._7[:,p[0],p[1],p[2],p[3],p[4],p[5],p[6]]
   
              
if __name__ == '__main__':
  import time
  import timeit
  
  import energy, energymap

  print '\nPyCAMM test script'
  print 'Karol Langner, 2004'
  print '----------------------------\n'

  print 'loading test molecules from PYCAMM files...'
  m1 = camm({'PYCAMM':'_chrom.out.short'})
  m2 = camm({'PYCAMM':'_strands.A.U.out.short'})

  N, tol = 10, 1.0E-09

#  print energy.energymax(m1,m2,3,10)

  L = 9
  E = energy.H2C*energy.energy1D(m1, m2, L)
  for i in range(L+1): print 'Level %i energy: %.3f' %(i, Numeric.sum(E[:i+1]))
 
  print '\nEnergy calculation benchmark'
  for l in range(L+1):
    t = time.time()
    for i in range(N): energy.energy(m1, m2, l)
    print '  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t)
  print '\nEnergy1D calculation benchmark'
#  for l in range(L+1):
#    t = time.time()
#    for i in range(N): energy.energy1D(m1, m2, l)
#    print '  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t)
#  print '\nEnergy2D calculation benchmark'
#  for l in range(L+1):
#    t = time.time()
#    for i in range(N): energy.energy2D(m1, m2, l)
#    print '  %i evaluations of %i level energy in %.3f seconds.' %(N, l, time.time()-t)

  print '\nTesting invariance with respect to translation'
  T = Numeric.array([5.0, 5.0, 5.0])
  m1.translate(T); m2.translate(T)
  X = [abs(x) < tol for x in (energy.H2C*energy.energy1D(m1,m2,L)-E)/E]
  for i in range(L+1):
    if X[i]: print '  level', i, 'energy is invariant with respect to translation'
    else: print '  level', i, 'energy is NOT invariant with respect to translation'

  print '\nTesting invariance with respect to rotation'
  Ax, Ay, Az = Numeric.pi/3.0, Numeric.pi/3.0, Numeric.pi/3.0
  m1.rotate(Ax, Ay, Az); m1.updateCAMM()
  m2.rotate(Ax, Ay, Az); m2.updateCAMM()
  X = [abs(x) < tol for x in (energy.H2C*energy.energy1D(m1,m2,L)-E)/E]
  for i in range(L+1):
    if X[i]: print '  level', i, 'energy is invariant with respect to rotation'
    else: print '  level', i, 'energy is NOT invariant with respect to rotation'

#  print '\n8. Coordinate (Dipole moment) rotation.'
#  t = timeit.Timer('coor.rotate([[1.0,0.1,-10.01]], 1.0, 2.3, -4.52)', 'import coor')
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
