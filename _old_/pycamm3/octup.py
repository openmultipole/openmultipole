PYMOLECULE = '/home/langner/karol/projects/intercalation/utils/pymolecule/'

import sys

try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""
  
sys.path.append(PYMOLECULE)
import fcoor


def unpack(pycamm):
  octup = Numeric.zeros((3,3,3), Numeric.Float)
  octup[0,0,0] = pycamm[0]
  octup[1,1,1] = pycamm[1]
  octup[2,2,2] = pycamm[2]
  octup[0,1,1] = pycamm[3]
  octup[1,0,1] = pycamm[3]
  octup[1,1,0] = pycamm[3]
  octup[0,0,1] = pycamm[4]
  octup[0,1,0] = pycamm[4]
  octup[1,0,0] = pycamm[4]
  octup[0,0,2] = pycamm[5]
  octup[0,2,0] = pycamm[5]
  octup[2,0,0] = pycamm[5]
  octup[0,2,2] = pycamm[6]
  octup[2,0,2] = pycamm[6]
  octup[2,2,0] = pycamm[6]
  octup[1,2,2] = pycamm[7]
  octup[2,1,2] = pycamm[7]
  octup[2,2,1] = pycamm[7]
  octup[1,1,2] = pycamm[8]
  octup[1,2,1] = pycamm[8]
  octup[2,1,1] = pycamm[8]
  octup[0,1,2] = pycamm[9]
  octup[0,2,1] = pycamm[9]
  octup[1,0,2] = pycamm[9]
  octup[1,2,0] = pycamm[9]
  octup[2,0,1] = pycamm[9]
  octup[2,1,0] = pycamm[9]
  return Numeric.array(octup)

def pack(octup):
  pycamm = Numeric.zeros((10,), Numeric.Float)
  pycamm[0] = octup[0,0,0]
  pycamm[1] = octup[1,1,1]
  pycamm[2] = octup[2,2,2]
  pycamm[3] = octup[0,1,1]
  pycamm[4] = octup[0,0,1]
  pycamm[5] = octup[0,0,2]
  pycamm[6] = octup[0,2,2]
  pycamm[7] = octup[1,2,2]
  pycamm[8] = octup[1,1,2]
  pycamm[9] = octup[0,1,2]
  return Numeric.array(pycamm)
  
def rotate(octup, rot):
    trot = Numeric.transpose(rot)
    O = []
    for i in octup:
        a = unpack(i)
        a = Numeric.dot(a, rot)
        a = Numeric.swapaxes(a, 1, 2)
        a = Numeric.dot(a, rot)
        a = Numeric.swapaxes(a, 1, 2)
        a = Numeric.swapaxes(a, 0, 2)
        a = Numeric.dot(a, rot)
        a = Numeric.swapaxes(a, 0, 2)
        O.append(pack(a))
    return Numeric.array(O)
