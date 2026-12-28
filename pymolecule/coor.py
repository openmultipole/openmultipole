# PyMolecule module
# Karol Langner, 2005

import numpy

from camm_pyscf import kabsch

from .__def__ import join, coordinate2symbol, symbol2coordinate, angs2bohr, bohr2angs, atomicmass

def Coordinates2Symbols(coor):
  """ Transforms an array of 3D coordinate indexes to symbols. """
  return join([coordinate2symbol[i] for i in coor], '')
  
def Symbols2Coordinates(sym):
  """ Transforms an array of 3D coordinate symbols to indexes. """
  return [symbol2coordinate[s] for s in sym]

def CoordinateCount2Symbols(count):
  """ Transforms a 3D coordinate count, [NX,NY,NZ], to an array of coordinate symbols. """
  sym = join([coordinate2symbol[i]*count[i] for i in range(3)], '')
  return sym

def Symbols2CoordinateCount(sym):
  """ Transforms an array of 3D coordinate symbols to a coordinate count, [NX,NY,NZ]. """
  return [sym.count(coordinate2symbol[i]) for i in range(3)]
    
def translate(coor, T):
  """
  Syntax: translate(coor, T)
    Returns the coordinates coor translated by the vector T. Care should be taken
  that coor and T are in the same units.
  """
  return coor + T

def rotation(Ax, Ay, Az):
  """
  Syntax: rotation(Ax, Ay, Az)
    Returns the matrix A of the rotation by the angles Ax, Ay, and Az (in radians)
  around the x, y, and z axes, in this order. Coordinates in rows are rotated by coor.dot(A).
  """
  (sx, sy, sz), (cx, cy, cz) = numpy.sin([Ax, Ay, Az]), numpy.cos([Ax, Ay, Az])
  return numpy.array([[cy*cz,            cy*sz,            -sy],
                      [sx*sy*cz - cx*sz, sx*sy*sz + cx*cz, sx*cy],
                      [cx*sy*cz + sx*sz, cx*sy*sz - sx*cz, cx*cy]])

def angles(A):
  """
  Syntax: angles(A)
    Returns the angles Ax, Ay, Az for which rotation(Ax, Ay, Az) gives the matrix A.
  """
  cy = numpy.hypot(A[0,0], A[0,1])
  if cy < 1e-9:   # Ax and Az turn around the same axis
    return numpy.arctan2(-A[2,1], A[1,1]), numpy.arctan2(-A[0,2], cy), 0.0
  return numpy.arctan2(A[1,2], A[2,2]), numpy.arctan2(-A[0,2], cy), numpy.arctan2(A[0,1], A[0,0])

def rotate(coor, Ax, Ay, Az):
  """
  Syntax: rotate(coor, Ax, Ay, Az)
    Returns the coordinates coor rotated by the angles Ax, Ay, and Az around the
  x, y, and z axes, respectively. Note the angles should be given in radians.
  """
  return numpy.dot(coor, rotation(Ax, Ay, Az))

def center(coor):
  """
  Syntax: center(coor)
    Returns the geometric center of the coordiantes set coor.
  """
  return numpy.mean(coor, axis=0)

def COM(coor, nuclear):
  """
  Syntax: COM(coor, nuclear)
    Returns the center of mass of the coordinates coor of atoms with the given
  nuclear charges, using the masses of the most common isotopes.
  """
  return numpy.average(coor, axis=0, weights=[atomicmass[int(n)] for n in nuclear])

def rms(coor1, coor2):
  """
  Syntax: rms(coor1, coor2)
    Returns the root mean square distance between corresponding points.
  """
  return numpy.sqrt(numpy.mean(numpy.sum((numpy.asarray(coor2) - coor1)**2, axis=1)))

def align(coor1, coor2):
  """
  Syntax: align(coor1, coor2)
    Aligns two sets of  coordinates, which are assumed to have the same
  amount of coordinates and order. The actual transformations are done on
  the second set: a rotation and subsequent translation.
    Returns the alignment rotation and translation, and the RMS of the two
  final coordinate sets, in the order: Ax, Ay, Az, T, RMS.
  """
  rot, T, RMS = kabsch(coor2, coor1)
  return angles(rot.T) + (T, RMS)
