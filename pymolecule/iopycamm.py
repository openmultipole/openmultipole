from numpy import array, zeros
Float = float

from .__def__ import NCAMMS
from .coor import Symbols2CoordinateCount, CoordinateCount2Symbols

# Directives for PYCAMM format
CAMMtitle = ['ADDITIVE ATOMIC MULTIPOLES', 'CUMULATIVE ATOMIC MULTIPOLES']
_N = ['#N', 'NUMBER OF CENTERS']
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

def loadPYCAMM(mol, filename, asarray=False):
  """ Syntax: loadPYCAMM5(mol, filename)
      Loads a PYCAMM data filename into the PyMolecule object mol.
  """
  mol.units = 'atomic'
  mol.NCAMM = -1
  f = open(filename, 'r')
  if asarray:
    mol.CAMM, mol.NCAMM, mol.CAMMmap, mol.Ncenters, mol.coor, mol.elements = [], [], [], [], [], []
  for line in f:
    line = line.strip().upper()
    if line in CAMMtitle:
        if asarray:
            pass #mol.CAMM, mol.NCAMM, mol.CAMMmap, mol.Ncenters, mol.coor, mol.elements = [], [], [], [], [], []
        else:
            mol.CAMM, mol.NCAMM, mol.CAMMmap, mol.Ncenters, mol.coor, mol.elements = [], 0, [], 0, [], []
    if line in _N:
        Ncenters = int(next(f).strip())
        if asarray:
            mol.Ncenters.append(Ncenters)
            mol.CAMM.append([[]]*Ncenters)
            mol.CAMMmap.append([])
            Npoints = len(mol.Ncenters)
        else:
            mol.Ncenters = Ncenters
            mol.CAMM = [[]]*mol.Ncenters
            mol.CAMMmap = []
    elif _N[1] in line:
        Ncenters = int(line.split()[3])
        if asarray:
            mol.Ncenters.append(Ncenters)
            mol.CAMM.append([[]]*Ncenters)
            mol.CAMMmap.append([])
            Npoints = len(mol.Ncenters)
        else:
            mol.Ncenters = Ncenters
            mol.CAMM = [[]]*mol.Ncenters
            mol.CAMMmap = []
    if line in _coor:
      blank = next(f)
      lines = [next(f) for j in range(Ncenters)]
      coor = array([[float(x) for x in l.split()[1:]] for l in lines])
      elements = [l.split()[0] for l in lines]
      if asarray:
        mol.coor.append(coor)
        mol.elements.append(elements)
      else:
        mol.coor = coor
        mol.elements = elements
    if line.strip() and line.split()[0] in _q:
      NCAMM = 0 if asarray else max(0, mol.NCAMM)
      line = next(f)
      if line.strip() == "" or line.strip()[0] == "X":
        line = next(f)
      q = array([float(line.split()[1])] + [float(next(f).split()[1]) for j in range(Ncenters-1)])
      if asarray:
        mol.NCAMM.append(NCAMM)
        mol.CAMMmap[Npoints-1].extend([[0,0,0]])
        for i in range(Ncenters):
          mol.CAMM[Npoints-1][i] = mol.CAMM[Npoints-1][i] + [q[i]]
      else:
        mol.NCAMM = NCAMM
        mol.CAMMmap.extend([[0,0,0]])
        for i in range(Ncenters):
          mol.CAMM[i] = mol.CAMM[i] + [q[i]]
    for i in range(len(MMM)):
      if line.strip().upper() in MMM[i] or "MOMENTS OF RANK %i " %i in line or "MOMENTS OF RANK %i\n" %i in line:
        #print line.strip()
        NCAMM = i if asarray else max(i, mol.NCAMM)
        line = next(f)
        if line.strip() == "":
            line = next(f)
        x = []
        for n in range(Ncenters):
            x.append([])
        coorcount = []
        while line.strip() != "" and not line.strip() in MMM[i+1] and not "END" in line:
            if line.strip()[0] == "(":
                coorcount += [[int(x) for x in sym[1:-1].split(",")] for sym in line.strip().split()]
            else:
                coorcount += [Symbols2CoordinateCount(sym) for sym in line.strip().split()]
            for j in range(Ncenters):
                x[j] += [float(m) for m in next(f).split()[1:]]
            line = next(f)
        #print len(x[0]),len(x[1]),len(x[2])
        if asarray:
          mol.NCAMM[Npoints-1] = max(mol.NCAMM[Npoints-1], NCAMM)
          mol.CAMMmap[Npoints-1].extend(coorcount)
          for n in range(Ncenters):
            mol.CAMM[Npoints-1][n] = mol.CAMM[Npoints-1][n] + x[n]
        else:
          mol.NCAMM = NCAMM
          mol.CAMMmap.extend(coorcount)
          for n in range(Ncenters):
            mol.CAMM[n] = mol.CAMM[n] + x[n]
        if line.strip() == "":
            line = next(f)
  mol.CAMM = array(mol.CAMM)
#  mol.CAMMmap = array(mol.CAMMmap)
  f.close()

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
    f.write('%2s%14.6e\n' %(mol.elements[i], mol.q[i]))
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
