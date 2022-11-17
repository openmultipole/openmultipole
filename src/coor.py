# PyMolecule module
# Karol Langner, 2005

try:
  import numpy
except:
  raise ImportError, """Numerical Python (NumPy) is not installed."""
try:
  import scipy
  from scipy import optimize
except:
  raise ImportError, """Scientific Python (SciPy) is not installed."""

from string import join


import fcoor

from __def__ import coordinate2symbol, symbol2coordinate, angs2bohr, bohr2angs, atomicmass

def Coordinates2Symbols(coor):
  """ Transforms an array of 3D coordinate indexes to symbols. """
  return reduce(lambda s,i: s+coordinate2symbol[i], coor, '')
  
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

def rotate(coor, Ax, Ay, Az):
  """
  Syntax: rotate(coor, Ax, Ay, Az)
    Returns the coordinates coor rotated by the angles Ax, Ay, and Az around the
  x, y, and z axes, respectively. Note the angles should be given in radians.
  """
  return fcoor.rotate(coor, fcoor.rotation(Ax, Ay, Az))

def center(coor):
  """
  Syntax: center(coor)
    Returns the geometric center of the coordiantes set coor.
  """
  return numpy.sum(coor, axis=0)/len(coor)

def COM(coor, nuclear):
  return numpy.sum([coor[i]*atomicmass[int(nuclear[i])] for i in range(len(coor))], axis=0) / numpy.sum([atomicmass[int(nuclear[i])] for i in range(len(coor))], axis=0)

def align(coor1, coor2):
  """
  Syntax: align(coor1, coor2)
    Aligns two sets of  coordinates, which are assumed to have the same
  amount of coordinates and order. The actual transformations are done on
  the second set: a rotation and subsequent translation.
    Returns the RMS of the two final coordinate sets, the alignment rotation
  and the alignment translation, in the order: Ax, Ay, Az, T, RMS.
  """
  fit = optimize.fmin_powell(
                                  lambda X: fcoor.rms(coor1, translate(rotate(coor2, X[0], X[1], X[2]), X[3:])),
                                  (0.0,0.0,0.0, 0.0,0.0,0.0) )
  return fit[0], fit[1], fit[2], fit[3:], fcoor.rms(coor1, translate( rotate(coor2, fit[0],fit[1],fit[2]), fit[3:]))

def plane_axis(coor, i=0):
  """
  Syntax: def plane_axis(coor, i=0):
    Returns the parameters of the plane equation A*x+B*y+Cz+1=0
  that best fits the coordinate set coor. Fitting is done about the internal
  axis i (default is X axis, i=0).
  """
  j, k = (i+1)%3, (i+2)%3
  a, b, c = numpy.linalg.leastsq(
                        numpy.array(map(lambda p: [p[j], p[k], 1.0], coor)),
                        coor[:,i] )[0]
  P = numpy.ones((3,), numpy.float)
  P[i], P[j], P[k] = 1/c, -a/c, -b/c
  return P
 
def plane(coor):
  """
  Syntax: plane(coor)
    Returns the parameters of the plane equation A*x+B*x+Cz+1=0
  that best fits the coordinate set coor. Fitting is done about all three
  internal axes, and the best fit of three is returned.
  """
  fit = map(lambda i: plane_axis(coor, i), range(3))
  dev = map(lambda i: numpy.sum(abs(planar(coor, i, fit[i]))), range(3))
  mini = 0
  for i in range(1,3):
    if dev[i] < dev[mini]: mini = i
  return fit[mini]
  
def planar(coor, i=2, P=None):
  """
  Syntax: self.planar(coor, i=2, P=None)
    Translates and rotates the molecule's coordinates around (0,0,0) so that
  it lays in the plane defined by the parameters P, according to the plane equation
  P[0]*x+P[1]*y+P[2]*z+1=0, if given; if not, the best plane fit to the coordinates
  about the i-th axis is used.
  """
  j, k = (i+1)%3, (i+2)%3
  if not P: P = plane(coor)
  a, b, c = -P[j]/P[i], -P[k]/P[i], -1./P[i]
  T, A = numpy.zeros((3,), numpy.Float), numpy.zeros((3,), numpy.Float)
  T[i] = -c
  A[j] = -numpy.arctan(b)
  A[k] = numpy.arctan(a*numpy.cos(A[j]))
  return rotate(translate(coor, T), A[0], A[1], A[2])
