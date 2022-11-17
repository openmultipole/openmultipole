try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""
  

def energymap(mol1, mol2, func, Ts):
  E = []
  for T in Ts:
    mol1.translate(T)
    E.append(func(mol1,mol2))
    mol1.translate(-T)
  return Numeric.array(E)