from transform import I, T0
from camm import energ0, energ1, energ2, energ3

H2C = 627.499
B2A = 0.529177

def energy0(a,b,rota=I,rotb=I,Ta=T0,Tb=T0):
  """Return 0th order CAMM energy, transformation assumed identical."""
  return energ0(a.coord,b.coord,a.q,b.q,rota,rotb,Ta*B2A,Tb*B2A)*H2C

def energy1(a,b,rota=I,rotb=I,Ta=T0,Tb=T0):
  """Return 1st order CAMM energy, transformation assumed identical."""
  return energ1(a.coord,b.coord,a.q,b.q,a.dipol,b.dipol,rota,rotb,Ta*B2A,Tb*B2A)*H2C

def energy2(a,b,rota=I,rotb=I,Ta=T0,Tb=T0):
  """Return 2nd order CAMM energy, transformation assumed identical."""
  return energ2(a.coord,b.coord,a.q,b.q,a.dipol,b.dipol,a.quad,b.quad,rota,rotb,Ta*B2A,Tb*B2A)*H2C

def energy3(a,b,rota=I,rotb=I,Ta=T0,Tb=T0):
  """Return 3rd order CAMM energy, transformation assumed identical."""
  return energ3(a.coord,b.coord,a.q,b.q,a.dipol,b.dipol,a.quad,b.quad,a.octup,b.octup,rota,rotb,Ta*B2A,Tb*B2A)*H2C

def energy(lvl=0):
  """Returns a function from the above of the given level. Default -th order."""
  if lvl == 0:
    return energy0
  elif lvl == 1:
    return energy1
  elif lvl == 2:
    return energy2
  elif lvl == 3:
    return energy3
  else:
    return None
    
