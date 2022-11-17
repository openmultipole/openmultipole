PYMOLECULE = '/home/langner/karol/projects/intercalation/utils/pymolecule/'

import sys

try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""
  
sys.path.append(PYMOLECULE)
import fcoor


def unpack(pycamm):
  quad = Numeric.zeros((3,3), Numeric.Float)
  quad[0,0] = pycamm[0]
  quad[0,1] = pycamm[3]
  quad[0,2] = pycamm[4]
  quad[1,0] = pycamm[3]
  quad[1,1] = pycamm[1]
  quad[1,2] = pycamm[5]
  quad[2,0] = pycamm[4]
  quad[2,1] = pycamm[5]
  quad[2,2] = pycamm[2]
  return Numeric.array(quad)

def pack(quad):
  pycamm = Numeric.zeros((6,), Numeric.Float)
  pycamm[0] = quad[0,0]
  pycamm[1] = quad[1,1]
  pycamm[2] = quad[2,2]
  pycamm[3] = quad[0,1]
  pycamm[4] = quad[0,2]
  pycamm[5] = quad[1,2]
  return Numeric.array(pycamm)

def rotate(quads, rot):
  Q = []
  for q in quads:
     q = unpack(q)
     q = fcoor.rotate(q, rot)
     q = Numeric.swapaxes(q, 0, 1)
     q = fcoor.rotate(q, rot)
     q = Numeric.swapaxes(q, 0, 1)
     Q.append(pack(q))
  return Numeric.array(Q)
