try:
  import Numeric
except:
  raise ImportError, """Numerical Python (Numeric) is not installed."""
  

def energymap(mol1, mol2, func, Ts, L):
  E = Numeric.zeros((L+1,len(Ts)), Numeric.Float)
  for i in range(len(Ts)):
    T = Ts[i]
    mol1.translate(T)
    e = func(mol1,mol2, L)
    for j in range(L+1):
      E[j][i] = e[j]
    mol1.translate(-T)
  return E