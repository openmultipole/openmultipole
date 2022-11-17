#!/usr/bin/env/ python
"""This is a module providing interactive docking capabilities for VMD/CAVE
system. Use at Your own risk. :-)"""

### atomic radii ##########################################################
#
# Solvent accessible radii.
# For real SAS surface, subtract 1.4 and use it as the probe radius.
#
#radius = {'H':2.600,  'C':3.100,  'N':2.900,  'O':2.800,  'Al':1.300,
#          'Si':2.000, 'P':3.300,  'S':3.250}
radius = {'H':1.200,  'C':1.700,  'N':1.500,  'O':1.400,  'Al':1.300,
          'Si':2.000, 'P':1.900,  'S':1.850,  'Zn':1.800}

### initial setup #########################################################

import os, re
from math import *
from types import StringType

element=re.compile('('+'|'.join(radius.keys())+')')

try:
  import VMDCallback
  import molecule, graphics, trans, display, color, render
except:
  raise ImportError, "This module is to be used from within VMD only!"

try:
  import Numeric
except:
  raise ImportError, """Numerical Python extension (Numeric) is not available.
  Since it is not provided by VMD, You need to install a matching version
  of Python + Numeric and then let VMD know about them via $PYTHONHOME."""
try:
  import camm
except:
  raise ImportError, """The `camm' extension module by P. Kedzierski
  is not available. This is a compiled library of functions calculating
  CAMM potentials, fields and interaction energies."""

#
# Initial settings of VMD
#
trans.rotate('y',0.0)    # Switch off the contiguous rotation
display.set(projection = display.PROJ_ORTHO)
#
# Color scale: blue is minimal (-), green is 0.0, red max (+)
#
color.set_scale(method='BGR', midpoint=0.5, min=0.0, max=1.0)

#
# FIXME:
# Set the callback called when the user deletes a molecule, which is
# a representation of an instance of the class VMDObject. However, there is
# no way to delete all user references to the object, so what one can do:
#  1. Make the object unusable (e.g. change its attributes), or
#  2. Reload/regenerate the deleted object,
#  3. Hide all the instances within the module, so the user cannot
#     explicitly create or acces (reference) molecules, and let the module
#     do the bookkeeping.
# 2) seem annoying, 3) is probably the right way but may be cumbersome to
# implement as private attributes are nonexistant in Python. 1) doesn't
# need to be implemented anyway as the deletion makes the VMD object id
# unusable. However, if it will stay like this, it is good to delete
# other connected data (like graphical objects, grids, electrostatic data)
# in order to save memory. This is what the function below does (for now):
#

### global functions ######################################################

def delVMDObject(obj, args):
  '''This is a callback function for the VMDObject for the event of deletion
of a molecule from the VMD interface. It will be registered for every VMD
object created in VMDObject.__init__().'''
  if args[0] == obj.vmdid:  # If this is a deletion event of the graphical
    if args[1] == 0:        # representations assosciated with obj
      print 'Object %s has been deleted.' % obj.__repr__()
      obj.erase()
      VMDCallback.del_callback('initialize_structure', delVMDObject, obj)


### class VMDObject #######################################################

class VMDObject:
  '''Any object that has a (graphical) representation in VMD and therefore
can be operated using the VMD Molecules menu. Since it can be deleted
independently from VMD, it provides methods to hook up to the VMD deletion
event, and it is registered with a callback at creation time.'''
  #
  # In order to have unique names (the VMD molecule name is taken from the
  # file name and cannot be changed from Python script), an unique molecule
  # number is assigned for every instance. The number is remembered on the
  # class level (which makes it common to all instances).
  #
  number = 0
  def __init__(self):
    self.__class__.number = self.__class__.number + 1
    #
    # Every VMDObject should remember its vmdid, but it can only be assigned
    # when the (real) VMD object is created. This is done using the method
    # createVMDObject() which must be called by descendant classes (in
    # general, creation of an object in VMD requires object-specific
    # preparation).
    #
    self.vmdid = -1

  def createVMDObject(self, type, name):
    '''VMDObject.createVMDObject(type, name) -> None
A wrapper for molecule.load() method of VMD-embedded Python. Loads the
respective file or graphics, but it also finds and remembers the id of
the object.'''
    molecule.load(type, name)
    #
    # The list of object id's is searched from the end, as the newly created
    # object will be there.
    #
    ids = molecule.listall()
    ids.reverse()
    for id in ids:
      if molecule.structure_file(id) == name:
        self.vmdid = id
        break
    #
    # For evaluation how the screen position in VMD maps to the real
    # world coordinates, I need to store the original position of the
    # object in its own coordinates. I can get it from VMD immediately
    # after load time as the "center" vector, which is meant to shift
    # the molecule geometrical center to (0,0,0) prior to rotation:
    # WARNING: It does not work for Graphics objects (which do not
    # have any atoms)!
    #
    center = trans.get_center(self.vmdid)
    self.origin = -1.0 * Numeric.array(center)
    #
    # In order to handle the VMD originated deletion of the graphical
    # representation, one have to register appropriate callback.
    # The callback is unregistered by delVMDObject() itself.
    #
    VMDCallback.add_callback('initialize_structure', delVMDObject, self)

  def __del__(self):
    if not isinstance(self.erase, self._deleted): self.erase()

  def __repr__(self):
    return 'VMDObject%d' % self.__class__.number

  __str__ = __repr__

  class _deleted:
    '''A class giving only an explanation at any attempt to use its instance.
Instance of this class is used to replace attributes of a deleted object.'''
    msg = 'This object has been deleted and it is not usable anymore.'
    def __call__(self, *args, **keywds):
      return self.msg
    def __str__(self):
      return self.msg
    __repr__ = __str__

  def erase(self):
    'Erases the object data and the associated VMD object.'
    #
    # Since it will be called in response to either the VMD deletion event
    # or from python, the associated VMD object may still exist or may not.
    # Better to do it cleanly.
    #
    try:
      molecule.delete(self.vmdid)
    except ValueError:
      pass
    #
    # Delete the instance attributes (apart from the id and some other)
    #
    for atr in dir(self):
      if not (atr in ('__doc__', 'vmdid', 'filename')):
        delattr(self, atr)
    #
    # Make all the other (class) attributes share the same instance
    # of _deleted object. Actually, the list of the class-level attributes
    # is taken from the __class__ object, but the new attributes are set
    # locally for the instance, so they affect nor the class neither the
    # other instances.
    #
    tmpinst = self._deleted()
    for atr in dir(self.__class__):
      if not (atr in ('__doc__', '__module__', '__del__')):
        setattr(self, atr, tmpinst)
    #
    # Python <= 2.0 does not list special __methods__ via dir():
    #
    for atr in ('__str__', '__repr__'):
      setattr(self, atr, tmpinst)


### class Molecule ########################################################

class Molecule(VMDObject):
  def __init__(self, cammfile):
    """__init__(self, cammfile)
Initialises the molecule and it's electrostatic distribution as defined
in cammfile. It also loads the molecule into VMD and stores the id."""
    VMDObject.__init__(self)  # base constructor
    self.filename = cammfile
    name = os.path.splitext(os.path.basename(cammfile))[0]
    self.name = name + '%d' % self.__class__.number
    atoms= []
    camm = []
    octup= []
    file = open(cammfile)
    while 1:
      line = file.readline()
      if not line: break
      row  = line.split()
      try:
        #
        # 10 numbers in a row mean octupole moments
        #
        new = map(float, row)
        if len(new) == 10:
          #
          # For easier calculations, store them in row-major order
          # of the 3x3x3 tensor:  xxx xxy xxz | yxx yxy yxz | zxx zxy zxz
          #                       xyx xyy xyz | yyx yyy yyz | zyx zyy zyz
          #                       xzx xzy xzz | yzx yzy yzz | zzx zzy zzz
          # which, due to symmetry, is the same as:
          #                0. XXX XXY XXZ |1. XXY XYY XYZ |2. XXZ XYZ XZZ
          #                   XXY XYY XYZ |   XYY YYY YYZ |   XYZ YYZ YZZ
          #                   XXZ XYZ XZZ |   XYZ YYZ YZZ |   XZZ YZZ ZZZ
          # ---------------------------------------------------------------
          #                          0   1   2   3   4   5   6   7   8   9
          # The input line order is XXX YYY ZZZ XYY XXY XXZ XZZ YZZ YYZ XYZ
          # which translates to index ordering like:
          #                         [0]   [0 4 5] [4 3 9] [5 9 6]
          #                         [1]   [4 3 9] [3 1 8] [9 8 7]
          #                         [2]   [5 9 6] [9 8 7] [6 7 2]
          #
          #new=[new[0],new[4],new[5],new[4],new[3],new[9],new[5],new[9],new[6],
          #     new[4],new[3],new[9],new[3],new[1],new[8],new[9],new[8],new[7],
          #     new[5],new[9],new[6],new[9],new[8],new[7],new[6],new[7],new[2]]
          octup.append(new)
      except:  # Not octupoles?
        try:   # name, x, y, z, q, dipx, dipy, dipz, Qxx, Qyy, ...
          new = map(float, row[1:])   # Drop atom name
          if len(new) in (3,4,7,13):
            atoms.append(row[0])
            #
            # Wee need to reorder quadrupole components, if provided
            #
            #if len(new) == 13:
              #
              # input order of quadrupole components is:  0  1  2  3  4  5
              #                                          XX YY ZZ XY XZ YZ
              # but we need them in row-major order of the 3x3 tensor:
              #                       [[xx xy xz] [yx yy yz] [zx zy zz]]
              # which is by symmetry: [[XX XY XZ] [XY YY YZ] [XZ YZ ZZ]]
              # and by indexes:       [[ 0  3  4] [ 3  1  5] [ 4  5  2]]
              # Starting from 7:      [[ 7 10 11] [10  8 12] [11 12  9]]
              #
              #try:
              #  new[7:] = [ new[7], new[10], new[11], 
              #             new[10],  new[8], new[12], 
              #             new[11], new[12],  new[9]]
              #except IndexError:
              #  raise ValueError, "Insufficient quadrupole data"
              # FIXME ponizsza linia tez pod kontrole tego if, jesli
              # wylaczam komentarz:
            camm.append(new)
          elif len(new) > 7:
            raise ValueError, "Insufficient quadrupole data"
        except:
          pass # drop all other lines
    #
    # Additional checks
    #
    if len(atoms) == 0:
      raise ValueError, "No atoms in file " + cammfile
    if (len(octup) > 0) and (len(camm) != len(octup)):
      raise ValueError, """Error at loading CAMM from %s:
the number of octupole moment lines (%d) does not match other (%d)""" % (
      cammfile, len(octup), len(camm))
    #
    # Converting data to Numeric arrays
    #
    camm = Numeric.array(camm)
    self.atoms = atoms
    self.coord = camm[:,:3] * 0.529177  # Bohrs -> Angstroms
    if camm.shape[1] > 3:
      self.q     = Numeric.reshape(camm[:,3:4],(camm.shape[0],)).copy()
    if camm.shape[1] > 4:
      self.dipol = camm[:,4:7].copy()
      if self.dipol.shape[1] != 3:
        raise ValueError, "Insufficient dipole data"
    if camm.shape[1] > 7:
      self.quad  = camm[:,7:].copy()    # Number of components checked earlier
    if octup:
      self.octup = Numeric.array(octup)
    del camm
    del octup
    #
    # The table of atomic radii will be used many times, so it is better
    # to make it once
    #
    def name2radius(name):
      for i in range(len(name)):
        if name[i].isalpha(): break
      if radius.has_key(name[i:i+2]):
        return radius[name[i:i+2]]
      elif radius.has_key(name[i]):
        return radius[name[i]]
      else:
        return 1.0  # default
    self.radii = Numeric.array(map(name2radius, self.atoms))
    #
    # OK, now we have the coordinates and electrostatic data, but the molecule
    # should be loaded into VMD itself. For this, a temporary PDB file is
    # generated.
    #
    pdbfile = open(self.name, 'w')  # FIXME: should use x-plat tmp dir
    pdbline = 'HETATM%5d %-4s LIG     1H   %8.3f%8.3f%8.3f\n'
    nr = 0
    for at in atoms:
      nr = nr+1
      # Only atomic symbol should be written out, otherwise atom colors
      # are screwed
      el = element.search(at)
      if not el: el='X'
      else:
        next = el.end()
        el=el.group()
        # This will allow to easily select out atoms marked respectively
        # in the dat file, like those "subtracted", by VMD selection
        # all not name ".X"
        if at[next:next+1] in ['0', 'x', 'X']:
          el = el+at[next:next+1]
      pdbfile.write(pdbline % ((nr, el) + tuple(self.coord[nr-1])))
    pdbfile.close()
    #
    # Base class method is called for the sake of the bookkeeping of the
    # created VMD object
    #
    self.createVMDObject('pdb', pdbfile.name)
    os.remove(pdbfile.name) # erase the temporary file

  def __str__(self):
    s = ''
    for i in range(len(self.atoms)):
      s = s + '%-6s %8.3f%8.3f%8.3f %8.3f\n' % ((self.atoms[i],)
          + tuple(self.coord[i]) + (self.q[i],))
    return s

  def __repr__(self):
    return 'Molecule("' + self.filename + '")'

  def potential(self, grid):
    """potential(self, grid) -> values
Calculates the electrostatic potentials on a grid of points and returns
a sequence of values of the same length. The points must be provided in
a 2D Numeric array, with coordinates along last axis. Assumes that the points
provided are in the same coordinate system as the instance molecule
(self.coord)."""
    #
    # Differences in x, y, z:
    # The resulted table has shape (len(grid), len(atoms), 3), and it
    # is a 2D array of vectors.
    #
    rvec = Numeric.subtract(grid[:,Numeric.NewAxis], self.coord)
    #
    # Square root of the sum of squares along coordinate (last) axis
    #
    dist = Numeric.sum(Numeric.multiply(rvec,rvec,rvec),axis=2)
    Numeric.sqrt(dist, dist)
    #
    # Now the shape of dist has points along first (0) axis and atoms along
    # the second (rvec has the third (2) axis for x,y,z components).
    # Calculation of atomic charges-generated electrostatic potentials is 
    # simply a summation of q/dist along the last (atom) axis.
    #
    ep = Numeric.divide(self.q, dist)
    ep = Numeric.sum(ep, axis=1)
    return ep  #FIXME
    #
    # The electrostatic potential coming from atomic dipole moments.
    # self.dipol has the shape (natoms, 3), and we need to calculate
    # a (npoints, natoms) array of scalar products with rvec of shape
    # (npoints, natoms, 3).
    #
    epdip = Numeric.multiply(self.dipol[Numeric.NewAxis,:], rvec)
    epdip = Numeric.sum(epdip, axis=2)  # sum along coordinate axis
    #
    # It is more efficient to store the subsequent powers of R in
    # one reusable array:
    #
    distN = Numeric.power(dist,-3.0)    # R^-3
    Numeric.multiply(epdip, distN, epdip)
    epdip = Numeric.sum(epdip, axis=1)  # sum along atom axis
    Numeric.add(ep, epdip, ep)
    #
    # Electric potential around atomic quadrupole moments
    # It is very easy to calculate as a sum over i,j of QijRiRj,
    # i and j being one of x, y, z, and times R^-5. There is also
    # an opportunity to reduce the memory usage: the double loop over
    # quadrupole components is a short one (3x3 turns) and it reduces
    # the memory consumption 9 times, as compared to "fully-Numeric"
    # solution.
    #
    Numeric.power(dist, -5.0, distN)    # R^-5
    epquad = Numeric.zeros(rvec.shape[:2], Numeric.Float)
    for i in range(3):
      for j in range(3):
        Numeric.multiply(rvec[...,i], rvec[...,j], epquad)
        Numeric.multiply(self.quad[Numeric.NewAxis,:,3*i+j], epquad, epquad)
        Numeric.multiply(epquad, distN, epquad)   # * R^-5
        #
        # Since the epquad array will be overwritten in next turn, the
        # calculated contribution must be added now to the total ep.
        # Of course, it must be summed first along the atom axis:
        #
        Numeric.add(ep, Numeric.sum(epquad, axis=1), ep)
    #
    # Enough for now
    # see lines 3892+ in tlen:backup/mul_v25.f
    #
    return ep

  def surf_grid(self, density=1):
    '''surf_grid(self, density=1) -> points
Returns a 2D Numeric array of points on the surface of the molecule.'''
    #
    # Construct a regular icosahedron contained within an unit sphere.
    # If the icosahedron is oriented such that two opposite vertices are at
    # (0,0,1) and (0,0,-1), the other vertices are on two staggered circles of
    # radii 2/5 sqrt(5), at heights +1/5 sqrt(5) and -1/5 sqrt(5). The
    # coordinates of the other points can be calculated by rotation around
    # 0Z axis by multiplies of the angle 2pi/5.
    #
    vert = [(0., 0., 1.)]        # Upper pole
    #
    # The upper and lower slices of the icosahedron are constructed by
    # rotation of starting point at x0=0, y0=2/5 sqrt(5), z = +-sqrt(5)/5
    # by angles a=(0,1,2,3,4)*2pi/5 (upper slice) or a+pi/5 (lower slice).
    #
    angle = (2/5.) * pi * Numeric.arange(5)
    sina1 = Numeric.sin(angle)
    cosa1 = Numeric.cos(angle)
    angle = angle + pi/5
    sina2 = Numeric.sin(angle)
    cosa2 = Numeric.cos(angle)
    r = (2 * sqrt(5.)) / 5.
    z = 0.5 * r
    x0 = 0.0
    y0 = r
    for i in range(5):
      x = x0*cosa1[i] - y0*sina1[i]
      y = x0*sina1[i] + y0*cosa1[i]
      vert.append( (x, y, z) )       # Upper slice
      x = x0*cosa2[i] - y0*sina2[i]
      y = x0*sina2[i] + y0*cosa2[i]
      vert.append( (x, y, -z) )      # Lower slice
    vert.append( (0., 0., -1.) )     # Lower pole
    #
    # Here the grid is made more dense, if requested by the density parameter.
    # Increase in density by one means dividing all edges in two, which
    # quadruples the number of triangles.
    #
    if density>4: density=4
    dens = 1
    while dens < density:
      dens = dens + 1
      #
      # The polyhedron is still centered at (0,0,0) and is contained within
      # unit sphere. To keep every vertice on the sphere, we need to divide
      # the coordinates of middle-edge points by their distance from origin,
      # what makes the distance == 1. Fortunately, this value is constant
      # for every subdivision level and may be calculated in advance from
      # the central angle between adjacent vertices:
      #
      cang = 2*asin(sqrt(0.5 - 0.1*sqrt(5.0))) / 2**(dens-1)
      rlen = cos(cang)
      #
      # Calculate distance matrix
      #
      dist = Numeric.array(vert)
      dist = Numeric.subtract(dist[:,Numeric.NewAxis], dist)
      dist = Numeric.sum(Numeric.multiply(dist,dist,dist), 2)
      Numeric.sqrt(dist,dist)
      #
      # Where are the edges? The length of the edge will be slightly smaller
      # than the length of the arc:
      #
      edge = Numeric.less(dist, 2*cang)
      npt  = len(dist)
      #
      # The loop goes over the upper triangle of edge matrix and it does not
      # count false "edges" (i,i) on the diagonal.
      #
      for i in range(npt-1):
        for j in range(i+1, npt):
          if edge[i,j]:
            x, y, z = (Numeric.add(vert[i], vert[j]) / 2.0) / rlen
            vert.append( (x, y, z) )
    #
    # Now the template grid need to be copied, scaled and translated for
    # every atom in the molecule.
    #
    vert = Numeric.array(vert)
    #
    # Outer multiplication here makes two things at once: replicates the
    # points times the number of atoms and scales them by respective atomic
    # radii. The outcome is a 3D array, but it can be easily reshaped as the
    # order of elements is correct. Before reshaping, this 3D shape makes the
    # translation rather convenient -- it means simply adding the atomic
    # coordinates to the point coordinates. In order to use broadcasting rules
    # of Numeric, a new axis needs to be added to coord array, which makes it
    # to be repeated along the point axis of the vert array (see Numeric
    # manual, chapter 7 "Pseudo Indices".
    #
    vert = Numeric.multiply.outer(self.radii,vert)
    Numeric.add(vert, self.coord[:,Numeric.NewAxis,:], vert)
    vert.shape = (vert.shape[0]*vert.shape[1], 3)
    #
    # The distance matrix is calculated now between the grid points and
    # the atoms. We need it here to discard points within the radii of any
    # other atom.
    #
    dist = Numeric.subtract(vert[:,Numeric.NewAxis], self.coord)
    dist = Numeric.sum(Numeric.multiply(dist,dist,dist),axis=2)
    Numeric.sqrt(dist, dist)
    #
    # The array of allowed distances is constructed simply by repeating the
    # table of atomic radii (slightly reduced to account for finite precision)
    #
    rad = self.radii - 0.002
    rad = Numeric.repeat(rad[Numeric.NewAxis,:], len(dist))
    #
    # Now, discarding the points which are within radii of any of the atoms
    # is as simple as one instruction.
    # compress(cond, tab, axis) -- discards elements which do not meet cond
    # alltrue(tab, axis) -- checks, whether all elments along axis are true
    # greater(tab1, tab2) -- checks which elements in tab1 are greater than
    #                        the respective ones in tab2
    # The instruction below can be read as follow: "Keep only the entries
    # along the first dimension of vert (axis 0), for which all distances to
    # atoms (atom axis in dist and rad is 1) are greater than their respective
    # radii".
    #
    return Numeric.compress(
           Numeric.alltrue(Numeric.greater(dist, rad), 1), vert, 0)


### class Scale ###########################################################

class Scale(VMDObject):
  '''Represent a color and vector scales for the potential and fields.
Only one object of this class should be instantiated and it is done by the
module itself, so there is one global scale. The object is asked by Grid
instances at drawing time for color and vector coordinates, and the scale
can be globally set here. Since the object has a graphical representation
it can provide a visual reference in the VMD window. In contrary to other
VMDObject's, deletion of '''

### class Grid ############################################################

class Grid(VMDObject):
  '''Represents a grid on which electrostatic properties and fields can
be calculated, and which can be used to display them in VMD.'''

  def __init__(self, points):
    '''Initialize the Grid with pre-calculated array of points.
The array can be provided in form of a file (if "points" is a string),
in form of a Numeric array, or a sequence convertible to an array)'''
    VMDObject.__init__(self)  # base constructor
    self.name = 'Grid%d' % self.__class__.number
    if type(points) == type('string'):
      #
      # The points can be provided in a file, e.g. calculated using
      # M.Connolly program. Just 3 floats per line (point).
      # However, if there are 4 or 7 numbers in line, the latter are
      # treated as (initial or testing) potential and field components.
      #
      points = Numeric.array( [map(float, line.split())
                               for line in open(points).readlines()
                               if not line.lstrip().startswith('#')] )
    elif type(points) != type(Numeric.array([])):
      points = Numeric.array(points)
    if (len(points.shape) == 2) and (points.shape[1] == 7):
      self.field = points[:,4:]
      points     = points[:,:4]
    else:
      self.field     = None
    if (len(points.shape) == 2) and (points.shape[1] == 4):
      self.potential = points[:,3]
      points         = points[:,:3]
    else:
      self.potential = None
    if (len(points.shape) != 2) or (points.shape[1] != 3):
      raise ValueError('The array of points has incorrect shape')
    else:
      self.points = points
    #
    # A grid has always graphical representation, although it doesn't seem
    # necessary to draw it at the time of instantiation.
    # Again, the management of the associated VMD graphical object is done
    # by the base class.
    #
    self.createVMDObject('graphics', self.name)
    #
    # The above method is supposed to calculate the position of the
    # center of the object in their own coordinate frame. However, it
    # does not work for graphical objects without atoms and therefore
    # I calculate it myself and also I let VMD know where it is.
    #
    self.origin = Numeric.sum(self.points)/len(self.points)
    trans.set_center(self.vmdid, list(-1 * self.origin))
    #
    # The radius is for spheres or cones (base radius) of the graphical
    # representation
    #
    self.style     = 'dots'

  def __repr__(self):
    return self.name + ' (%d points)' % len(self.points)

  __str__ = __repr__

  def setPotential(self, pot):
    if len(pot) == len(self.points):
      pot = Numeric.array(pot)
      if len(pot.shape) != 1:
        raise ValueError('Incorrect shape of the potential array')
      self.potential = pot
    else:
      raise ValueError('Incorrect length of the potential array')

  def addPotential(self, pot):
    #
    # Checking of length and size is done via self.setPotential()
    #
    oldpot = self.potential
    self.setPotential(pot)
    if oldpot != None:
      Numeric.add(self.potential, oldpot, self.potential)

  def setField(self, field):
    if len(field) == len(self.points):
      field = Numeric.array(field)
      if (len(field.shape) != 2) or (field.shape[1] != 3):
        raise ValueError('Incorrect shape of the field array')
      self.field = field
    else:
      raise ValueError('Incorrect length of the field array')

  def addField(self, field):
    #
    # Checking of length and size is done via self.setField()
    #
    oldfield = self.field
    self.setField(field)
    if oldfield != None:
      Numeric.add(self.field, oldfield, self.field)

  def clear(self):
    self.potential = None
    self.field     = None
    if self.style in ["field", "dynamic"]:
      self.draw(style='dots')
    else:
      self.update()

  #
  # for VMDColorFromEP and VMDVectorEF; FIXME for a scale object
  #
  upper  = Numeric.array( [1.0, 0.0, 0.0] )  # red (+)
  middle = Numeric.array( [1.0, 1.0, 1.0] )  # white (0)
  lower  = Numeric.array( [0.0, 0.0, 1.0] )  # blue (-)
  epscale= 10.0
  efscale= 15.0
  radius = 0.1
  #
  # FIXME: bug in VMD causes wrong radius to be passed
  # values 1.4 - 1.6 are OK on IRIX64 (by experiment) but on Linux/i86
  # just nothing works (the radius is always 1.0)
  #coneradius = 1.4
  coneradius = 0.1   # Fixed the bug myself
                     # in lines 107 (cylinder) and 279 (cone) of
                     # vmd-1.7.1/src/py_graphics.C there is
                     #   double radius = 1.0;
                     # and it should be:
                     #   float radius = 1.0;

  def VMDColorFromEP(self, idx):
    '''Grid.VMDColorFromEP(self, idx) -> (float, float, float)
Returns a tuple of (R,G,B) color components related to electrostatic
potential value at point idx, using the current color scale.'''
    #
    # for now: FIXME for a scale object
    ep = self.potential[idx] * self.epscale
    if ep >  1.0: ep =  1.0
    if ep < -1.0: ep = -1.0
## Discrete scale, independent of VMD global color scale #########
#   if ep >= 0:
#     color = (1.0 - ep)*self.middle + ep*self.upper
#   else:
#     color = (1.0 + ep)*self.middle - ep*self.lower
#   if (idx % 50 == 0): print color
#   return tuple(color)
## Quasi-smooth color scale, manageable using VMD UI #############
    #
    # Colors wit indexes 18-1023 belong to VMD color scale
    #
    return int( (ep+1.0)*503 + 17 )

  def VMDVectorEF(self, idx, ef=None):
    '''VMDVectorEF(self, idx, ef=None) -> (base, point)
Takes the componenets of the electric field at point idx and scales
them according to the current scale. The ef parameter, if provided,
is used instead of self.field. It may be needed for drawing modified,
e.g. "dynamic" fields.'''
    base = self.points[idx]
    if ef is None:
      point = self.field[idx] * self.efscale + base
    else:
      point = ef[idx] * self.efscale + base
    return (tuple(base), tuple(point))

  def update(self):
    '''Grid.update(self) -> None
Updates the graphical representation of the grid using (presumably)
changed potential. If the current style of drawing (self.style) is for
potential only, this metod only updates the color values. If the field
representation needs to be updated, this method simply calls Grid.draw().'''
    if self.style in ('dots', 'balls', 'spheres'):
      #
      # colors are at even numbers:
      #
      for i in range(len(self.points)):
        nr = i*2
        graphics.replace(self.vmdid, nr)
        graphics.color(self.vmdid, self.VMDColorFromEP(i))
    else:
      self.draw()

  def draw(self,style=None,cutoff=None):
    '''Grid.draw(self,style=None,cutoff=None) -> None
Draw the grid itself, intervening every object drawn with a new color.
This way the change in colors on the grid can be done without recreation
of the other graphics primitives. Hopefully this is more effective :-).
Well anyway, every object has to be preceded by its color.
The style controls object representing the electrostatic properties, and it
can be one of "dots", "balls" (small spheres), "vectors", "field" or
"dynamic".  If "dots" or "balls" style is used, only the electrostatic
potential is depicted (by means of color scale), if available. If
"vectors", "field" or "dynamic" style is requested, the field properties
must be available (or an exception is raised). The field vectors are
illustrated as small cones.  This method always draws everything from
scratch, deleting the existing graphical primitives. For redrawing the
colors only (for potential), call Grid.update().
If cutoff is nonzero and not None it causes all the wectors (cones)
whose legth is shorter than cutoff*(base radius) to appear as dots instead
of cones, to make a less dense display.'''

    if not (cutoff is None) or (not hasattr(self, 'cutoff')):
      self.cutoff = cutoff
    if not (style in (None, 'dots', 'balls', 'spheres', 'field', 'vectors', 'dynamic')):
      raise ValueError("Allowed styles: "+
                       "'dots', 'balls' or 'spheres', 'field', 'vectors', 'dynamic'")
    graphics.delete(self.vmdid, 'all')
    if style is None:
      style = self.style
    else:
      self.style = style
    if style == 'dots':
      if self.potential != None:
        for i in range(len(self.points)):
          graphics.color(self.vmdid, self.VMDColorFromEP(i))
          graphics.point(self.vmdid, tuple(self.points[i]))
      else:
        for v in self.points:
          graphics.color(self.vmdid, 'white')
          graphics.point(self.vmdid, tuple(v))
    elif style in ('balls', 'spheres'):
      if self.potential != None:
        for i in range(len(self.points)):
          graphics.color(self.vmdid, self.VMDColorFromEP(i))
          graphics.sphere(self.vmdid, tuple(self.points[i]), self.radius)
      else:
        for v in self.points:
          graphics.color(self.vmdid, 'white')
          graphics.sphere(self.vmdid, tuple(v), self.radius)
    elif style == 'field':
      if self.field == None:
        raise ValueError('The electrostatic field is undefined')
      if self.potential != None:
        for i in range(len(self.points)):
          graphics.color(self.vmdid, self.VMDColorFromEP(i))
          base, point = self.VMDVectorEF(i)
          if self.cutoff:
            avgl = Numeric.sum(Numeric.fabs(self.field[i]*self.efscale))/3.0
            if avgl >= self.radius*self.cutoff:
              graphics.cone(self.vmdid, base, point, self.coneradius)
            else:
              graphics.point(self.vmdid, tuple(self.points[i]))
          else:
            graphics.cone(self.vmdid, base, point, self.coneradius)
      else:
        for v in self.points:
          graphics.color(self.vmdid, 'white')
          base, point = self.VMDVectorEF(i)
          graphics.cone(self.vmdid, base, point, self.coneradius)
    elif style == 'vectors':
      if self.field == None:
        raise ValueError('The electrostatic field is undefined')
      if self.potential != None:
        for i in range(len(self.points)):
          graphics.color(self.vmdid, self.VMDColorFromEP(i))
          base, point = self.VMDVectorEF(i)
          graphics.line(self.vmdid, base, point, width=2)
      else:
        for v in self.points:
          graphics.color(self.vmdid, 'white')
          base, point = self.VMDVectorEF(i)
          graphics.line(self.vmdid, base, point, width=2)
    elif style == 'dynamic':
      if self.field == None:
        raise ValueError('The electrostatic field is undefined')
      if self.potential == None:
        raise ValueError('The electrostatic potential is undefined')
      dynfield = self.field * Numeric.sign(self.potential)[:,Numeric.NewAxis]
      for i in range(len(self.points)):
        graphics.color(self.vmdid, self.VMDColorFromEP(i))
        base, point = self.VMDVectorEF(i,dynfield)
        if self.cutoff:
          avgl = Numeric.sum(Numeric.fabs(self.field[i]*self.efscale))/3.0
          if avgl >= self.radius*self.cutoff:
            graphics.cone(self.vmdid, base, point, self.coneradius)
          else:
            graphics.point(self.vmdid, tuple(self.points[i]))
        else:
          graphics.cone(self.vmdid, base, point, self.coneradius)
    else:
      raise ValueError('Undefined style "%s"' % style)

class docking_info(VMDObject):
  grid_shift = 0.0

def has_everything(world):
  return hasattr(world, 'receptor') and hasattr(world, 'ligand') \
         and hasattr(world, 'grid')

def get_rot(mol):
  '''get_rot(mol) -> 3x3 Numeric.array
Utility function returning rotation VMD rotation matrix for object mol
as a Numeric.array shaped 3x3.'''
  rot = Numeric.array(trans.get_rotation(mol.vmdid))
  rot.shape=(4,4)
  return rot[:3,:3]
  
def calc_rel_position(mol1, mol2):
  '''calc_rel_position(mol1, mol2) -> 3x1 Numeric.array
Function calculating position vector of mol2 in relation to mol1 as the
difference between the geometrical centers of the molecules. The
position reflect the orientation of the molecules in VMD display.
It is calculated using information from mol.origin and
trans.get_center(mol.vmdid).
FIXME:
It currently does not use trans.get_trans shift so it must be the same
for both objects. It prevents using mouse for translations!.
'''
  center1 = Numeric.array(trans.get_center(mol1.vmdid))
  center2 = Numeric.array(trans.get_center(mol2.vmdid))
  # Skala powinna byc jednakowa dla wszystkich obiektow, zapewnia to
  # callback_calc.
  # VMD podaje wektory translacji we wspolrzednych ekranowych, wiec
  # trzeba je przeskalowac do wspolrzednych czasteczek:
  # FIXME get_trans part
  return (mol2.origin - mol1.origin) + (center2 - center1)

def callback_calc(world, dummy):
  try:  # Work around a bug
    display.update_off()
  except:
    pass
  #
  # Ustaw jednakowa skale wszystkiego
  #
  scale = trans.get_scale(world.receptor.vmdid)
  if world.vmdid != -1:
    trans.set_scale(world.vmdid, scale)
  trans.set_scale(world.grid.vmdid, scale)
  trans.set_scale(world.ligand.vmdid, scale)
  
  #
  # czytaj macierz rotacji receptora
  # I will calculatr translation vector in relation to the receptor, so
  # here I provide zero vector
  #
  world.receptor.rot = get_rot(world.receptor)
  world.receptor.tr  = Numeric.array((0.0, 0.0, 0.0))

  #
  # Poniewaz obliczenie pol i potencjalow zaklada, ze siatka porusza sie zawsze
  # razem z receptorem, na wszelki wypadek trzeba aktualne polozenie receptora
  # zaaplikowac do siatki, zeby to co widac odpowiadalo temu, co jest liczone.
  #
  trans.set_trans(world.grid.vmdid, trans.get_trans(world.receptor.vmdid))
  trans.set_rotation(world.grid.vmdid, trans.get_rotation(world.receptor.vmdid))
  trans.set_center(world.grid.vmdid, trans.get_center(world.receptor.vmdid))
  trans.fix(world.grid.vmdid, 1)
  trans.fix(world.receptor.vmdid, 1)

  #
  # czytaj macierz rotacji ligandu oraz jego przesuniecie wzgledem
  # receptora
  #
  world.ligand.rot   = get_rot(world.ligand)
  world.ligand.tr    = calc_rel_position(world.receptor, world.ligand)

  r_rot, r_tr, l_rot, l_tr  = (world.receptor.rot, world.receptor.tr,
                               world.ligand.rot, world.ligand.tr)
  #
  # licz energie oddzialywan
  #
  r_coord, r_q, r_dip, r_qad, r_oct = (world.receptor.coord, world.receptor.q,
           world.receptor.dipol, world.receptor.quad, world.receptor.octup)
  l_coord, l_q, l_dip, l_qad, l_oct = (world.ligand.coord, world.ligand.q,
           world.ligand.dipol, world.ligand.quad, world.ligand.octup)
  r_coord = r_coord / 0.529177  # Angstrom -> Bohr
  l_coord = l_coord / 0.529177
  energy = camm.energ3(r_coord, l_coord, r_q,   l_q,   r_dip, l_dip,
                       r_qad,   l_qad,   r_oct, l_oct, r_rot, l_rot, r_tr, l_tr)

  #
  # Licz roznice pol i potencjalow na siatce, rysuj aktualne. Macierz
  # rotacji siatki jest taka jak receptora, zapewnilem to powyzej.
  # Natomiast wektor polozenia siatki wzgledem receptora, ktory
  # definiuje nam uklad odniesienia (ma tr=(0,0,0)), trzeba obliczyc:
  #
  g_rot = r_rot
  g_tr  = calc_rel_position(world.receptor, world.grid)
  points = world.grid.points / 0.529177  # Angstrom -> Bohr
  r_ep, r_ef = camm.efoct(points, r_coord, r_q, r_dip, r_qad, r_oct,
                          g_rot, g_tr, r_rot, r_tr, world.grid_shift)
  l_ep, l_ef = camm.efoct(points, l_coord, l_q, l_dip, l_qad, l_oct,
                          g_rot, g_tr, l_rot, l_tr, world.grid_shift)
  world.grid.setPotential( r_ep)
  world.grid.addPotential(-l_ep)
  world.grid.setField( r_ef)
  world.grid.addField(-l_ef)
  world.grid.update()

  #
  # rysuj (wartosc) energii
  #
  if world.vmdid < 0:
    top = molecule.get_top()
    world.createVMDObject('graphics',world.__class__.__name__)
    molecule.set_top(top)
  world.energy  = 'E(R-4)=%.5f' % energy
  scale         = trans.get_scale(world.receptor.vmdid)
  world.position= (0.7/scale, -1/scale, 0.5/scale)
  graphics.replace(world.vmdid, 0)
  graphics.color(world.vmdid, 'white')
  graphics.replace(world.vmdid, 1)
  graphics.text(world.vmdid, world.position, world.energy)
  trans.fix(world.vmdid, 1)
  trans.set_rotation(world.vmdid, [1.0, 0.0, 0.0, 0.0, \
                                   0.0, 1.0, 0.0, 0.0, \
                                   0.0, 0.0, 1.0, 0.0, \
                                   0.0, 0.0, 0.0, 1.0])
  trans.set_trans   (world.vmdid, [0.0, 0.0, 0.0])
  trans.fix(world.vmdid, 1)
  try:  # Work around a bug
    display.update_on()
  except:
    pass

def rgb_render(world, dummy=None):
  # Cheap and fast
  filename = world.renderfile + '%04d.rgb' % world.rendernr
  world.rendernr = world.rendernr + 1
  render.render('snapshot',filename)

def pov_render(world, dummy=None):
  # High quality
  filename = world.renderfile + '%04d.pov' % world.rendernr
  world.rendernr = world.rendernr + 1
  render.render('POV3',filename)

callback_render = pov_render

_docking_world = docking_info()
  
def start(style=None,cutoff=None, render=None, radius=None):
  '''Funkcja rozpoczyna dokowanie: rejestruje funkcje liczaca
  oddzialywania, zamraza polozenie receptora i siatki itd. Opcjonalne
  parametry:
    style    styl rysowania siatki
    cutoff   is passed as the grid attribute and used at the time the
             grid is drawn. If nonzero and not None it causes all the
             wectors (cones) whose legth is shorter than cutoff*base radius 
             to appear as dots instead of cones, to make a less dense
             display.
    render   jesli podany, wlacza generowanie plikow POV-Ray w kazdym
             update ekranu. Podany string bedzie podstawa nazwy.
    radius   jesli podany, to pola i poelencjaly na siatce beda liczone
             z odlegloscia do siatki zwiekszona o wartosc radius
'''
  # powinna ladowac receptor, ligand i siatke do globalnego obiektu
  # aby za kolejnym uruchomieniem (np. po poprawieniu polozenia receptora
  # na ekranie) nie pytala ponownie o pliki
  world = _docking_world
  assert isinstance(world, docking_info)
  if radius is not None:
    world.grid_shift = radius
  if (style is None) and not has_everything(world):
    style = 'field'
  while not has_everything(world):
    #
    # Pytanie o pliki .dat, jezeli dane CAMM nie sa jeszcze znane
    # (np. z poprzedniego uruchomienia start_docking())
    #
    if not hasattr(world, 'receptor'):
      plik_rec = raw_input('\nPodaj nazwe pliku CAMM receptora:  ')
      world.receptor = Molecule(plik_rec)
    if not hasattr(world, 'grid'):
      plik_grid= raw_input('\nPodaj nazwe pliku siatki receptora:')
      world.grid     = Grid(plik_grid)
    if not hasattr(world, 'ligand'):
      plik_lig = raw_input('\nPodaj nazwe pliku CAMM ligandu:    ')
      world.ligand   = Molecule(plik_lig)
    if cutoff is not None:
      world.grid.cutoff = cutoff
  #
  # Zafiksuj i pokaz wszystkie obiekty. Siatki jeszcze nie rysujemy
  # bo jeszcze nie ma policzonych pol i potencjalow.
  # Ligand zostanie uwolniony (i ew. pokazany) za chwile.
  #
  # center = trans.get_center(world.receptor.vmdid)
  for obj in molecule.listall():
    # trans.set_center(obj, [0.0, 0.0, 0.0])
    # trans.set_center(obj, center)
    trans.fix(obj, 1)
  trans.show(world.receptor.vmdid, 1)
  trans.show(world.grid.vmdid, 1)
  
  #
  # Aktualizuj wszystko w biezacym polozeniu
  #
  callback_calc(world, None)
  world.grid.draw(style)
  #print 'skala receptora:', trans.get_scale(world.receptor.vmdid)

  #
  # Zarejestruj funkcje do obliczen oddz., pol i potencjalow
  # oraz druga do renderingu filmu
  #
  VMDCallback.add_callback('display_update', callback_calc, world)
  if type(render) is StringType:
    world.renderfile = render
    if not hasattr(world, 'rendernr'):
      world.rendernr = 0
    VMDCallback.add_callback('display_update', callback_render, world)
  #print VMDCallback.callbacks['display_update']

  #
  # Zrob ligand aktywnym (nie "Top", aby nie zmieniac pozycji)
  #
  trans.fix (world.ligand.vmdid, 0)
  trans.show(world.ligand.vmdid, 1)

  #
  # Wypisz informacje, jak zakonczyc dokowanie.
  #
  print '\n\nDocking has started. Manipulate the ligand until satisfied.'
  print 'Run stop() to finish.\n\n'

def stop():
  # Wyrejestruj funkcje dokujaca i renderujaca
  world = _docking_world
  assert isinstance(world, docking_info)
  VMDCallback.del_callback('display_update', callback_calc, world)
  if hasattr(world, 'renderfile'):
    VMDCallback.del_callback('display_update', callback_render, world)
  # Usun napis energii
  graphics.replace(world.vmdid, 1)
  graphics.color(world.vmdid, 'white')
  # Pozwol na ruszanie wszystkim, co bylo zamrozone
  for obj in molecule.listall():
    trans.fix(obj, 0)


def xx():
  world = _docking_world
  assert isinstance(world, docking_info)
  callback_calc(world, None)

### EOF ###################################################################
