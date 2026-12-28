'''Submodule for analytical calculation of electric field and electrostatic potential'''
__author__='''Wiktor 'Nanotekton' Beker'''

from numpy import array

from camm_pyscf.interaction import multipole_energy_pairs

from .multipoles import moments, rank


def potential(mol1, point, L=None, full=0):
  '''potential(PyMultipoles_instance,point,L=None,full=0)
returns electrostatic potential at point 'point' (vector) using CAMMs up to level L
(full has no effect, because the potential does not depend on the truncation scheme)'''
  L = rank(mol1) if L is None else L
  return float(multipole_energy_pairs(*moments(mol1, L), [point], [[1.0]], [(0,0,0)]).sum())

def field(mol1, point, L=None, full=0):
  '''field(PyMultipoles_instance,point,L=None,full=0)
returns electric field (vector) at point 'point' (vector) using CAMMs up to level L
(full has no effect, as for the potential)'''
  L = rank(mol1) if L is None else L
  # the energy of a unit dipole d is -d.F
  axes = [(1,0,0), (0,1,0), (0,0,1)]
  return -array([multipole_energy_pairs(*moments(mol1, L), [point], [[1.0]], [axis]).sum() for axis in axes])
