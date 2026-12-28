# Module with molecule object type, for various applications.
# Karol Langner, 2004.

from os.path import exists, splitext

from numpy import array

from . import coor
from .__def__ import element2nuclear
from .ioxyz import loadXYZ, saveXYZ, loadNXYZ, saveNXYZ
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
      self.loadmap = {'XYZ':loadXYZ, 'NXYZ':loadNXYZ, 'XML':loadXML, 'GAMESS':loadGAMESS}
    if not hasattr(self, 'savemap'):
      self.savemap = {'XYZ':saveXYZ, 'NXYZ':saveNXYZ, 'XML':saveXML}
    if filename:
      self.load(filename, filetype)
    if hasattr(self, 'elements'):
      if not hasattr(self, 'N'):
        self.N = len(self.elements)
      if not hasattr(self, 'nuclear'):
        self.nuclear = [element2nuclear.get(self.elements[i].capitalize(), 0.0) for i in range(self.N)]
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
        return array([self.coor[i] for i in range(self.N) if i in selection])
      if isinstance(selection[0], str):
        return array([self.coor[i] for i in range(self.N) if self.elements[i] in selection])
    elif selection == 'heavy':
      return array([self.coor[i] for i in range(self.N) if self.elements[i] != 'H'])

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
    Syntax: self.rotate(Ax, Ay, Az)
      Rotate the molecule's coordinates by the angles Ax, Ay, and/or Az around
    the x, y, and z axes, respectively, with the origin at point P.
     Use coor.rotate directly for greater speed.
    """
    P = array(P)
    self.coor = coor.rotate(self.coor - P, Ax, Ay, Az) + P
    self.__update__()
