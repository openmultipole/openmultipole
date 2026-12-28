from numpy import array

from .__def__ import NCAMMS
from .coor import Symbols2CoordinateCount, CoordinateCount2Symbols

# Directives for PYCAMM format
_N = ['#N', 'NUMBER OF CENTERS', '#NUMBER OF CENTERS']
_name = ['#NAMES','#ELEMENTS']
_coor = ['#COORDINATES', 'COORDINATES']
_q = ['#CHARGES', 'CHARGES']
_dip = ['#DIPOLES', 'DIPOLES']
_quad = ['#QUADRUPOLES', 'QUADRUPOLES']
_octup = ['#OCTUPOLES', 'OCTUPOLES']
_hexdec = ['#HEXADECAPOLES', 'HEXADECAPOLES']
_ditre = ['#DITRENTAPOLES', 'DITRENTAPOLES']
_64 = ['#TETRAHEXANTAPOLES', 'TETRAHEXANTAPOLES', 'N_6', '#N_6']
_6 = _64
_7 = ['#N_7', 'N_7']
_8 = ['#N_8', 'N_8']
_9 = ['#N_9', 'N_9']
_10 = ['#N_10', 'N_10']
_11 = []
_12 = []
_13 = []
_14 = []
_15 = []
_16 = []
_17 = []
MMM = [_q, _dip, _quad, _octup, _hexdec, _ditre, _6, _7, _8, _9, _10, _11, _12, _13, _14, _15, _16, _17]

def loadPYCAMM(mol, filename):
  """ Syntax: loadPYCAMM(mol, filename)
      Loads a PYCAMM data filename into the PyMolecule object mol.
  """
  mol.units = 'atomic'
  mol.CAMMmap = []
  with open(filename, 'r') as f:
    lines = [line.strip() for line in f]
  lines = iter([line for line in lines if line])
  for line in lines:
    if line.upper() in _N:
      mol.N = int(next(lines))
      CAMM = [[] for n in range(mol.N)]
    elif line.upper() in _coor:
      next(lines)
      atoms = [next(lines).split() for n in range(mol.N)]
      mol.elements = [atom[0] for atom in atoms]
      mol.coor = array([[float(x) for x in atom[1:4]] for atom in atoms])
    elif line.upper() in _q or line.startswith(('X', 'Y', 'Z', '(')):
      if line.upper() in _q:
        mol.CAMMmap.append([0,0,0])
      elif line.startswith('('):
        mol.CAMMmap += [[int(x) for x in sym.strip('()').split(',')] for sym in line.split()]
      else:
        mol.CAMMmap += [Symbols2CoordinateCount(sym) for sym in line.split()]
      for n in range(mol.N):
        CAMM[n] += [float(x) for x in next(lines).split()[1:]]
  mol.CAMM = array(CAMM)

def savePYCAMM(mol,filename):
  f = open(filename,'w')
  f.write('#NUMBER OF CENTERS\n'+str(mol.N)+'\n')
  f.write('#COORDINATES\n')
  f.write('%11s%14s%14s\n' %('X','Y','Z'))
  for i in range(mol.N):
    data = (mol.elements[i], mol.coor[i][0], mol.coor[i][1], mol.coor[i][2])
    f.write('%2s%14.6e%14.6e%14.6e\n' %data)
  f.write('#CHARGES\n')
  for i in range(mol.N):
    f.write('%2s%14.6e\n' %(mol.elements[i], mol.CAMM[i][0]))
  for i in range(1,NCAMMS.index(len(mol.CAMMmap))+1):
    f.write(MMM[i][0]+'\n')
    CAMMrange = range(NCAMMS[i-1], NCAMMS[i])
    data = tuple([CoordinateCount2Symbols(mol.CAMMmap[j]) for j in CAMMrange])
    format = '%16s' + '%14s'*(len(CAMMrange)-1) + '\n'
    f.write(format %data)
    format = '%2s' + '%14.6e'*len(CAMMrange) + '\n'
    for n in range(mol.N):
      data = (mol.elements[n],) + tuple([mol.CAMM[n][j] for j in CAMMrange])
      f.write(format %data)
  f.close()
