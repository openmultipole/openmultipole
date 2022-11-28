from .__def__ import angs2bohr, bohr2angs

def loadPDB(mol, filename):
  from numpy import array
  lines = open(filename, 'r').readlines()
  mol.elements = []
  mol.coor = []
  for line in lines:
    l = line.split()
    if l[0] in ['ATOM','HETATM']:
      el = l[len(l)-1]
      x = float(l[5])
      y = float(l[6])
      z = float(l[7])
      mol.elements.append(el)
      mol.coor.append([x,y,z])
  mol.N = len(mol.elements)
  mol.coor = array(mol.coor)
  mol.file = filename
  mol.filetype = 'PDB'
