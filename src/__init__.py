# Module with molecule object type, for various applications.
# Karol Langner, 2004.

from os.path import exists, splitext

try:
  from numpy import float, arctan, array, cos, sum, zeros
  Float = float
except:
  raise ImportError("""Numerical Python (Numeric) is not installed. Some features will not work.""")

from .__def__ import angs2bohr, element2nuclear
from .ioxyz import loadXYZ, saveXYZ, loadNXYZ, saveNXYZ
from .iopdb import loadPDB
from .ioxml import loadXML, saveXML
from .iogamess import loadGAMESS


class PyMolecule:
  """
  The molecule class is the base type for molecule objects.
    New molecule objects can be initiated by calling molecule(opt={}),
  where opt is a dictionary of options. With no options, an empty new
  object (no contents), with default attributes, is created.
    If multiple filename names are given, they are read in the order given,
  overwriting the previously read data.
  
  Possible keys for opt are:
  - 'XYZ': filename name string to read XYZ data from
  - 'NXYZ': filename name string to read NXYZ data from
  """

  def __init__(self, filename=None, filetype=None):
    if not hasattr(self, '__type__'):
      self.__type__ = 'PyMolecule'
    if not hasattr(self, 'loadmap'):
      self.loadmap = {'XYZ':loadXYZ, 'NXYZ':loadNXYZ, 'PDB':loadPDB, 'XML':loadXML, 'GAMESS':loadGAMESS}
    if not hasattr(self, 'savemap'):
      self.savemap = {'XYZ':saveXYZ, 'NXYZ':saveNXYZ, 'XML':saveXML}
    if filename:
      self.load(filename, filetype)
    if hasattr(self, 'elements'):
      if not hasattr(self, 'N'):
        self.atoms = len(self.elements)
      if not hasattr(self, 'nuclear'):
        self.nuclear = map(lambda i: element2nuclear.get(self.elements[i], 0.0), range(self.N))
    self.__update__()
  
  def __update__(self):
    pass
  
  def load(self, filename=None, filetype=None):
    """
    Syntax: self.load(filename=None,filetype=None)
      Calls more specific functions for different filename formats. When the
    arguments are not given, molecule attributes are taken, if available.
    """
    if filename:
      if not filetype:
        filetype = splitext(filename)[1].strip('.').upper()
    else:
      try:
        filetype = self.filetype
      except:
        print('No file provided. Will not load.')
    if filename and filetype:
      if filetype.upper() in self.loadmap:
        if exists(filename):
          self.loadmap[filetype](self, filename)
        else:
          print('File '+filename+' was not found.')
      else: print('File type '+filetype+' not supported.')
    self.__update__()
  
  def save(self, filename=None, filetype=None):
    """
    Syntax: self.save(filename=None,filetype=None)
      Calls more specific functions for different filename formats.  When the
    arguments are not given, molecule attributes are taken, if available.
    """
    if filename:
      if not filetype:
        filetype = splitext(filename)[1].strip('.').upper()
    else:
      try:
        filetype = self.filetype
      except:
        print('No file provided. Will not save.')
    if filename and filetype:
      if filetype.upper() in self.savemap:
        self.savemap[filetype](self, filename)
      else: print('File type '+filetype+' not supported.')
    self.__update__()
    
  def subset(self, selection):
    """
    Syntax: self.subset(selection)
      Return a chosen subset of the molecule object coordinates, depending
    on the argument selection, which can be:
    --> None or 'all' (default), which both returns all coordinates
    --> a list of coordinate indexes to include, as integers,
    --> a list of elements to include, as strings,
    --> 'heavy', which includes all coordinates besides hydrogen ('H')
    """
    if selection in (None, 'all'):
      return self.coor
    elif isinstance(selection, list):
      if isinstance(selection[0], int):
        return array(map(lambda i: self.coor[i], filter(lambda i: i in selection, range(self.N))))
      if isinstance(selection[0], str):
        return array(map(lambda i: self.coor[i], filter(lambda i: self.elements[i] in selection, range(self.N))))
    elif selection == 'heavy':
      return array(map(lambda i: self.coor[i], filter(lambda i: self.elements[i] != 'H', range(self.N))))

  def translate(self, T):
    """
    Syntax: self.translate(T)
      Translates the molecule's coordinates by the vector T. Care should be taken
    that coor and T are in the same units.
    """
    self.coor = self.coor + T
    self.__update__()
  
  def rotate(self, Ax=0.0, Ay=0.0, Az=0.0, P=[0.0,0.0,0.0]):
    """
    Syntax: rself.otate(Ax, Ay, Az)
      Rotate the molecule's coordinates by the angles Ax, Ay, and/or Az around
    the x, y, and z axes, respectively, with the origin at point P.
     Use coor.rotate durectly for greater speed.
    """
    A = fcoor.rotation(Ax, Ay, Az)
    P = array(P)
    self.translate(-P)
    self.coor = fcoor.rotate(self.coor, A)
    self.translate(P)
    self.__update__()
  
  def planar(self, i=2, P=None):
    """
    Syntax: self.planar(coor, i=2, P=None)
      Translates and rotates the molecule's coordinates around (0,0,0) so that
    it lays in the plane defined by the parameters P, according to the plane equation
    P[0]*x+P[1]*y+P[2]*z+1=0, if given; if not, the best plane fit to the coordinates
    about the i-th axis is used. 
    """
    j, k = (i+1)%3, (i+2)%3
    if not P: P = coor.plane(self.coor)
    a, b, c = -P[j]/P[i], -P[k]/P[i], -1./P[i]
    T, A = zeros((3,), Float), zeros((3,), Float)
    T[i] = -c
    A[j] = -arctan(b)
    A[k] = arctan(a*cos(A[j]))
    self.translate(T)
    self.rotate(A[0], A[1], A[2])
        
if __name__ == '__main__':
  import timeit
  
  N = 1000
  
  print('\nPyMolecule test script')
  print('--------------------------------')
  testfile = 'molecules/uracyl.xyz'
  print('Loading test molecule from %s...' %testfile)
  m = PyMolecule(filename=testfile, filetype='XYZ')
  
  print('1. Coordinate translation.')
  t = timeit.Timer('coor.translate([[1.0,0.1,-10.01],[2.2,-0.2,18.18]], [0.001,0.002,0.003])', 'import coor')
  print(N, 'translations in %.4f seconds.\n' %min(t.repeat(10,N)))

  print('2. Coordinate rotation.')
  t = timeit.Timer('coor.rotate([[1.0,0.1,-10.01],[2.2,-0.2,18.18]], 1.0, 2.3, -4.52)', 'import coor')
  print(N, ' rotations in %.3f seconds.\n' %min(t.repeat(10,N)))
  
  print('3. RMS calculation.')
  t = timeit.Timer('fcoor.rms([[1.0,1.0,1.0]],[[2.0,2.0,2.0]])', 'import fcoor')
  print(N, ' calculations in %.3f seconds.\n' %min(t.repeat(10,N)))
  
  print('4. Coordinate alignment.')
  T, Ax, Ay, Az, RMS = coor.align(m1.subset('heavy'), m2.subset('heavy'))
  print(' Final RMS of heavy atoms (should be zero): %.2f' %RMS)
  print(' Final RMS of all atoms: %.2f\n' %fcoor.rms(m1.coor, coor.translate(coor.rotate(m2.coor, Ax, Ay, Az), T)))
  
  print('5. Fitting a plane to coordinates.')
  print('  Initial sum of z coordinates:', sum(m3.coor[:,2]))
  print('  Sum after fitting and transformation:', sum(coor.planar(m3.coor, 2)[:,2]))
