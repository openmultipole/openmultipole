from Numeric import sqrt,dot,zeros,ones,Float,absolute,outerproduct,divide,power,shape,transpose,multiply,innerproduct,array,sum,swapaxes

def Length(A):
  "Returns the length of any subscriptable object."
  n = 0
  for i in A:
    n = n + 1
  return n

def distances(mol1,mol2):
  "Returns the distance matrix of two objects, appropriatly ordered. The matrix has depth, with the third dimension holding the three spatial coordinates."
  N1 = Length(mol1.q)
  N2 = Length(mol2.q)
  d = zeros((N1,N2,3),Float)
  for i in range(N1):
    for j in range(N2):
      d[i,j] = (mol1.coord[i]-mol2.coord[j]).tolist()
  return d

def norms(d):
  "Returns the distance matrix norms. This is a 2D matrix."
  N1 = shape(d)[0]
  N2 = shape(d)[1]
  r = zeros((N1,N2),Float)
  for i in range(N1):
    for j in range(N2):
      r[i][j] = sqrt(dot(d[i][j],d[i][j]))
  return r

def inflate(a):
  b = []
  for i in a:
    b.append([i])
  return array(b)

def expand_quad(mol):
  N = Length(mol.atoms)
  Qs = zeros((N,3,3),Float)
  for i in range(N):
    quad = mol.quad[i]
    Qs[i,0,0] = quad[0]
    Qs[i,1,1] = quad[1]
    Qs[i,2,2] = quad[2]
    Qs[i,0,1] = quad[3]
    Qs[i,1,0] = quad[3]
    Qs[i,0,2] = quad[4]
    Qs[i,2,0] = quad[4]
    Qs[i,1,2] = quad[5]
    Qs[i,2,1] = quad[5]
  return Qs

def expand_oct(mol):
  N = Length(mol.atoms)
  Os = zeros((N,3,3,3),Float)
  for i in range(N):
    oct = mol.octup[i]
    Os[i,0,0,0] = oct[0]
    Os[i,1,1,1] = oct[1]
    Os[i,2,2,2] = oct[2]
    Os[i,0,1,1] = oct[3]
    Os[i,1,0,1] = oct[3]
    Os[i,1,1,0] = oct[3]
    Os[i,1,0,0] = oct[4]
    Os[i,0,1,0] = oct[4]
    Os[i,0,0,1] = oct[4]
    Os[i,0,0,2] = oct[5]
    Os[i,0,2,0] = oct[5]
    Os[i,2,0,0] = oct[5]
    Os[i,0,2,2] = oct[6]
    Os[i,2,0,2] = oct[6]
    Os[i,2,2,0] = oct[6]
    Os[i,1,2,2] = oct[7]
    Os[i,2,1,2] = oct[7]
    Os[i,2,2,1] = oct[7]
    Os[i,1,1,2] = oct[8]
    Os[i,1,2,1] = oct[8]
    Os[i,2,1,1] = oct[8]
    Os[i,0,1,2] = oct[9]
    Os[i,1,0,2] = oct[9]
    Os[i,0,2,1] = oct[9]
    Os[i,2,0,1] = oct[9]
    Os[i,1,2,0] = oct[9]
    Os[i,2,1,0] = oct[9]
  return Os

def energy_q_q(mol1,mol2,r=None):
  "Charges-charge interaction energy."
  if r == None:
    d = distances(mol1,mol2)
    r = norms(d)
  return sum(sum( divide(outerproduct(mol1.q,mol2.q),r) ))

def energy_q_dip(mol1,mol2,d=None,r3=None):
  "Charge-dipole interaction energy."
  if d == None:
    d = distances(mol1,mol2)
  if r3 == None:
    r3 = power(norms(d),3)
  m1 = sum(multiply(          d,      inflate(mol1.dipol)),2)
  m2 = sum(multiply( swapaxes(d,0,1), inflate(mol2.dipol)),2)
  E1  = -divide(m1*mol2.q,          r3 )
  E2 =  divide(m2*mol1.q,transpose(r3))
  return sum(sum( E1 + transpose(E2) ))

def energy_dip_dip(mol1,mol2,d=None,r3=None,r5=None):
  "Dipole-dipole interaction energy"
  if d == None:
    d = distances(mol1,mol2)
  if r3 == None:
    r3 = power(norms(d),3)
  if r5 == None:
    r5 = power(norms(d),5)
  m1 = sum(multiply(          d,      inflate(mol1.dipol)),2)
  m2 = sum(multiply( swapaxes(d,0,1), inflate(mol2.dipol)),2)
  n = dot(mol1.dipol,transpose(mol2.dipol))
  return sum(sum( divide(n,r3) - 3.0*divide(multiply(m1,transpose(m2)),r5) ))

def energy_q_quad(mol1,mol2,d=None,r5=None):
  "Charge-quadrupole interaction energy"
  if d == None:
    d = distances(mol1,mol2)
  if r5 == None:
    r5 = power(norms(d),5)
  N1 = Length(mol1.atoms)
  N2 = Length(mol2.atoms)
  s1 = zeros((N1,N2),Float)
  s2 = zeros((N2,N1),Float)
  Q1 = expand_quad(mol1)
  Q2 = expand_quad(mol2)
  for i in range(N1):
    for j in range(N2):
      dr = d[i][j]
      s1[i][j] = dot(dot(Q1[i],dr),dr)
      s2[j][i] = dot(dot(Q2[j],dr),dr)
  E02 = divide(s2*mol1.q, transpose(r5))
  E20 = divide(s1*mol2.q,           r5)
  return sum(sum( transpose(E02) + E20 ))

def energy_dip_quad(mol1,mol2,d=None,r5=None,r7=None):
  "Dipole-quadrupole interaction energy"
  if d == None:
    d = distances(mol1,mol2)
  if r5 == None:
    r5 = power(norms(d),5)
  if r7 == None:
    r7 = power(norms(d),7)
  N1 = Length(mol1.atoms)
  N2 = Length(mol2.atoms)
  Q1 = expand_quad(mol1)
  Q2 = expand_quad(mol2)
  m1 = sum(multiply(          d,      inflate(mol1.dipol)),2)
  m2 = sum(multiply( swapaxes(d,0,1), inflate(mol2.dipol)),2)
  s1 = zeros((N1,N2),Float)
  s2 = zeros((N2,N1),Float)
  for i in range(N1):
    for j in range(N2):
      dr = d[i][j]
      s1[i][j] = dot(dot(Q1[i],dr),dr)
      s2[j][i] = dot(dot(Q2[j],dr),dr)
  t1 = zeros((N1,N2),Float)
  t2 = zeros((N2,N1),Float)
  E = 0.0
  for i in range(N1):
    dip1 = mol1.dipol[i]
    quad1 = mol1.quad[i]
    for j in range(N2):
      dip2 = mol2.dipol[j]
      quad2 = mol2.quad[j]
      dr = d[i][j]
      t1 = (quad1[0]*dip2[0] + quad1[3]*dip2[1] + quad2[4]*dip1[2]) * dr[0] \
         + (quad1[3]*dip2[0] + quad1[1]*dip2[1] + quad2[5]*dip1[2]) * dr[1] \
         + (quad1[4]*dip2[0] + quad1[5]*dip2[1] + quad2[2]*dip1[2]) * dr[2]
      t2 = (quad2[0]*dip1[0] + quad2[3]*dip1[1] + quad2[4]*dip1[2]) * dr[0] \
         + (quad2[3]*dip1[0] + quad2[1]*dip1[1] + quad2[5]*dip1[2]) * dr[1] \
         + (quad2[4]*dip1[0] + quad2[5]*dip1[1] + quad2[2]*dip1[2]) * dr[2]
      #t1 = dot(Q1[i][0],dip2)*dr[0] + dot(Q1[i][1],dip2)*dr[1] + dot(Q1[i][2],dip2)*dr[2]
      #t2 = dot(Q2[j][0],dip1)*dr[0] + dot(Q2[j][1],dip1)*dr[1] + dot(Q2[j][2],dip1)*dr[2]
      E13 = -2.0*t2/r5[i][j] + 5.0*m1[i][j]*s2[j][i]/r7[i][j]
      E31 =  2.0*t1/r5[i][j] - 5.0*m2[j][i]*s1[i][j]/r7[i][j]
      E = E + E13 + E31
  #E13 = 2.0*divide(t1,r5) - 5.0*divide(multiply(s1,transpose(m2)),r7)
  #E31 = -2.0*divide(transpose(t2),r5) + 5.0*divide(transpose(multiply(s2,transpose(m1))),r7)
  return E#sum(sum( E13 + E31 ))

def energy_q_oct(mol1,mol2,d=None,r7=None):
  "Charge-quadrupole interaction energy"
  if d == None:
    d = distances(mol1,mol2)
  if r7 == None:
    r7 = power(norms(d),7)
  N1 = Length(mol1.atoms)
  N2 = Length(mol2.atoms)
  #u1 = zeros((N1,N2,3),Float)
  #u2 = zeros((N2,N1,3),Float)
  v1 = zeros((N1,N2),Float)
  v2 = zeros((N2,N1),Float)
  O1 = expand_oct(mol1)
  O2 = expand_oct(mol2)
  #u2b = zeros((N2,N1),Float)
  #u2c = zeros((N2,N1),Float)
  E = 0.0
  for i in range(N1):
    for j in range(N2):
      dr = d[i][j]
      v1 = dot(dot(dot(O1[i],dr),dr),dr)
      v2 = dot(dot(dot(O2[j],dr),dr),dr)
      E03 = mol1.q[i]*v1 / r7[i][j]
      E30 = -mol2.q[j]*v2 / r7[i][j]
      E = E + E03 + E30
  #E03 = divide(transpose((mol1.q*v2)),r7)
  #E30 = divide((mol2.q*v1),r7)
  return E#sum(sum( E03 + E30 ))