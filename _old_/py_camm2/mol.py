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

### class Molecule ########################################################

class Molecule:
  def __init__(self, cammfile):
    """__init__(self, cammfile)
Initialises the molecule and it's electrostatic distribution as defined
in cammfile. It also loads the molecule into VMD and stores the id."""
    self.filename = cammfile
    name = os.path.splitext(os.path.basename(cammfile))[0]
    self.name = name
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

  def __str__(self):
    s = ''
    for i in range(len(self.atoms)):
      s = s + '%-6s %8.3f%8.3f%8.3f %8.3f\n' % ((self.atoms[i],)
          + tuple(self.coord[i]) + (self.q[i],))
    return s

  def __repr__(self):
    return 'Molecule("' + self.filename + '")'

### EOF ###################################################################
