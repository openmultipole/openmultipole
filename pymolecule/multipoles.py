"""Cumulative atomic multipole moments (CAMM) of a molecule and the interaction energies between them."""
from numpy import array, einsum, zeros

from camm_pyscf import DMTP
from camm_pyscf.interaction import multipole_energy_pairs

from . import PyMolecule, coor
from .__def__ import NCAMMS, hartree2kcal
from .ioxml import loadXML, saveXML
from .iogamess import loadGAMESS
from .iopycamm import loadPYCAMM, savePYCAMM


def rank(mol):
  """ Highest rank of the moments of mol. """
  return NCAMMS.index(len(mol.CAMM[0]))

def moments(mol, L):
  """ Coordinates, moments up to rank L and their exponents, as used by camm_pyscf. """
  if L > rank(mol):
    raise ValueError('rank %i requested, but the moments go up to rank %i' %(L, rank(mol)))
  N = NCAMMS[L]
  return mol.coor, array(mol.CAMM, float)[:,:N], [tuple(k) for k in mol.CAMMmap[:N]]

def energy4D(mol1, mol2, L=None, full=0):
  """
  Interaction energy (hartree) for all pairs of centers and of ranks: E[i,j,l1,l2].
    L is the highest rank used (default: all moments available for both molecules).
  The expansion is truncated by the exponent (l1+l2 <= L), or by the moments
  (l1 <= L, l2 <= L) if full is not zero.
  """
  if L is None:
    L = min(rank(mol1), rank(mol2))
  return multipole_energy_pairs(*moments(mol1, L), *moments(mol2, L), lmax=2*L if full else L)

def energy3D(mol1, mol2, L=None, full=0):
  """ Interaction energy for all pairs of centers and levels: E[i,j,l1+l2]. """
  E = energy4D(mol1, mol2, L, full)
  N = E.shape[2]
  levels = zeros(E.shape[:2] + (2*N-1 if full else N,), float)
  for l1 in range(N):
    for l2 in range(N if full else N-l1):
      levels[:,:,l1+l2] += E[:,:,l1,l2]
  return levels

def energy2D(mol1, mol2, L=None, full=0):
  """ Interaction energy between the moments of ranks l1 and l2: E[l1,l2]. """
  return einsum('ijkl->kl', energy4D(mol1, mol2, L, full))

def energy1D(mol1, mol2, L=None, full=0):
  """ Interaction energy for each level l1+l2. There are 2L+1 levels if full is not zero, otherwise L+1. """
  return energy3D(mol1, mol2, L, full).sum(axis=(0,1))

def energy(mol1, mol2, L=None, full=0):
  """ Total interaction energy. """
  return float(energy4D(mol1, mol2, L, full).sum())

def energymap(mol1, mol2, func, Ts, L):
  """ Results of func(mol1, mol2, L), such as energy1D, with mol1 translated by each vector in Ts: E[level,i]. """
  E = zeros((L+1,len(Ts)), float)
  start = mol1.coor
  for i in range(len(Ts)):
    mol1.coor = start + Ts[i]
    E[:,i] = func(mol1, mol2, L)
  mol1.coor = start
  return E

class PyMultipoles(PyMolecule):
  """
  The camm class is derived from the Molecule class of PyMolecule. It is
  used to store CAMMs (Cumulative Atomic Multipole Moments), along with
  other data relevant to molecules.
  """
  
  def __init__(self, filename=None, filetype=None):
    if not hasattr(self, '__type__'):
      self.__type__ = 'PyMultipoles'
    if not hasattr(self, 'loadmap'):
      self.loadmap = {'PYCAMM':loadPYCAMM, 'XML':loadXML, 'GAMESS':loadGAMESS}
    if not hasattr(self, 'savemap'):
      self.savemap = {'PYCAMM':savePYCAMM, 'XML':saveXML}
    PyMolecule.__init__(self, filename=filename, filetype=filetype)

  def __update__(self):
    PyMolecule.__update__(self)
    if hasattr(self, 'AMM'):
      self.createAMM()
    if hasattr(self, 'MMM'):
      self.createMMM()

  def dmtp(self):
    """ The moments as a DMTP object of camm_pyscf. """
    return DMTP(self.coor, self.CAMM, self.CAMMmap, symbols=self.elements, name=getattr(self, 'name', ''), kind='CAMM')

  def rotate(self, Ax, Ay, Az, P=[0.0,0.0,0.0]):
    """ Rotates the coordinates and moments by the angles Ax, Ay and Az (radians) around the axes x, y and z, about point P. """
    rot = coor.rotation(Ax, Ay, Az).T
    new = self.dmtp().rotated(rot, P)
    self.coor, self.CAMM = new.origins, new.M
    self.__update__()
  
  def createCAMM(self, P=None):
    """ Cumulative moments from the additive ones (AMM), which are about the point P (default: center of mass). """
    self.center = coor.COM(self.coor, self.nuclear) if P is None else array(P, float)
    additive = DMTP([self.center]*self.N, self.AMM, self.CAMMmap)
    self.CAMM = additive.recentered(self.coor).M

  def createAMM(self, P=None):
    """ Additive atomic moments, all about the point P (default: center of mass). """
    self.center = coor.COM(self.coor, self.nuclear) if P is None else array(P, float)
    self.AMM = self.dmtp().recentered([self.center]*self.N).M
  
  def createMMM(self, P=None):
    """ Moments of the whole molecule about the point P (default: that of the additive moments, or the center of mass). """
    if P is not None or not hasattr(self, 'AMM'):
      self.createAMM(P)
    self.MMM = self.AMM.sum(axis=0)
