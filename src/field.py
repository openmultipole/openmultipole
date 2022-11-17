 # -*- coding: utf-8 -*-
#!/usr/bin/python
import ffield

'''Submodule for analytical calculation of electric field and electrostatic potential'''
__author__='''Wiktor 'Nanotekton' Beker'''

NCAMMS = [1,4,10,20,35,56,84,120,165,220,286,364,455,560,680,816,969]
              
def potential(mol1, point, L=None, full=0):
  '''potential(PyMultipoles_instance,point,L=None,full=0)
returns electrostatic potential at point 'point' (vector) using CAMMs up to level L'''

  if L == None:
    L = NCAMMS.index(len(mol1.CAMM[0]))
  N = NCAMMS[L]
  return ffield.potential(mol1.coor, point, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM],L,full)

def field(mol1, point, L=None, full=0):
  '''field(PyMultipoles_instance,point,L=None,full=0)
returns electric field (vector) at point 'point' (vector) using CAMMs up to level L'''
  if L == None:
    L = min(NCAMMS.index(len(mol1.CAMM[0])),8)
  L+=1
  N = NCAMMS[L]
  return     ffield.field(mol1.coor, point, mol1.CAMMmap[:N], [M[:N] for M in mol1.CAMM],L,full)

#if __name__=='__main__':
#  H=m.PyMultipoles('wodor.out','GAMESS')
#  a=m.PyMultipoles('donor.out','GAMESS')
#
#  P=array([[10.0,0.0,0.0],[0.0,10.0,0.0],[0.0,0.0,10.0]])
#
#  for p in P:
#    H.coor[0]=p
#    pH=m.energy(H,a,4)
#    print 'pH ok'
#    pt=potential(a,p,4)
#    print pH-pt
