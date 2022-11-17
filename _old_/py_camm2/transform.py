from Numeric import Float, cos, sin, zeros, dot, pi, identity, array

I = identity((3),Float)
T0 = zeros((3,),Float)

def rotation(Ax,Ay,Az,mode='rad'):
  if mode.upper() == 'deg':
    Ax = pi * Ax / 180.
    Ay = pi * Ay / 180.
    Az = pi * Az / 180.
  Ox = zeros((3,3), Float)
  Ox[0][0] = 1
  Ox[1][1] = cos(Ax)
  Ox[2][2] = cos(Ax)
  Ox[1][2] = -sin(Ax)
  Ox[2][1] = sin(Ax)
  Oy = zeros((3,3), Float)
  Oy[0][0] = cos(Ay)
  Oy[1][1] = 1
  Oy[2][2] = cos(Ay)
  Oy[0][2] = sin(Ay)
  Oy[2][0] = -sin(Ay)
  Oz = zeros((3,3), Float)
  Oz[0][0] = cos(Az)
  Oz[1][1] = cos(Az)
  Oz[2][2] = 1
  Oz[0][1] = -sin(Az)
  Oz[1][0] = sin(Az)
  return dot(dot(Ox,Oy),Oz)

def rotate(V,Ax,Ay,Az):
  return dot(rotation(Ax,Ay,Az),V)

def TransformMol(mol,rot,T):
    return TranslateMol(RotateMol(mol,rot),T)

def TranslateMol(mol,T):
	mol.coord = mol.coord + T
	return mol

def RotateMol(mol,rot):
    mol.coord = RotateCoors(mol,rot)
    mol.dipol = RotateDipoles(mol,rot)
    mol.quad = RotateQuadrupoles(mol,rot)
    mol.octup = RotateOctupoles(mol,rot)
    return mol

def RotateCoors(mol,rot):
    coord = []
    for i in mol.coord:
        coord.append(dot(rot,i))
    return array(coord)

def RotateDipoles(mol,rot):
    dipol = []
    for i in mol.dipol:
        dipol.append(dot(rot,i))
    return array(dipol)

def RotateQuadrupoles(mol,rot):
    quad = []
    for i in mol.quad:
        a = zeros((3,3),Float)
        a[0,0] = i[0]
        a[0,1] = i[3]
        a[0,2] = i[4]
        a[1,0] = i[3]
        a[1,1] = i[1]
        a[1,2] = i[5]
        a[2,0] = i[4]
        a[2,1] = i[5]
        a[2,2] = i[2]
        t = zeros((3,3),Float)
        t[0,0] = i[0]*rot[0,0] + i[3]*rot[0,1] + i[4]*rot[0,2]
        t[0,1] = i[0]*rot[1,0] + i[3]*rot[1,1] + i[4]*rot[1,2]
        t[0,2] = i[0]*rot[2,0] + i[3]*rot[2,1] + i[4]*rot[2,2]
        t[1,0] = i[3]*rot[0,0] + i[1]*rot[0,1] + i[5]*rot[0,2]
        t[1,1] = i[3]*rot[1,0] + i[1]*rot[1,1] + i[5]*rot[1,2]
        t[1,2] = i[3]*rot[2,0] + i[1]*rot[2,1] + i[5]*rot[2,2]
        t[2,0] = i[4]*rot[0,0] + i[5]*rot[0,1] + i[2]*rot[0,2]
        t[2,1] = i[4]*rot[1,0] + i[5]*rot[1,1] + i[2]*rot[1,2]
        t[2,2] = i[4]*rot[2,0] + i[5]*rot[2,1] + i[2]*rot[2,2]
        b = zeros((6,),Float)
        b[0] = rot[0,0]*t[0,0] + rot[0,1]*t[1,0] + rot[0,2]*t[2,0]
        b[1] = rot[1,0]*t[0,1] + rot[1,1]*t[1,1] + rot[1,2]*t[2,1]
        b[2] = rot[2,0]*t[0,2] + rot[2,1]*t[1,2] + rot[2,2]*t[2,2]
        b[3] = rot[0,0]*t[0,1] + rot[0,1]*t[1,1] + rot[0,2]*t[2,1]
        b[4] = rot[0,0]*t[0,2] + rot[0,1]*t[1,2] + rot[0,2]*t[2,2]
        b[5] = rot[1,0]*t[0,2] + rot[1,1]*t[1,2] + rot[1,2]*t[2,2]
        quad.append(b)
    return array(quad)

def RotateOctupoles(mol,rot):
    octup = []
    for i in mol.octup:
        a = zeros((3,3,3),Float)
        b = zeros((3,3,3),Float)
        a[0,0,0] = i[0]
        a[1,1,1] = i[1]
        a[2,2,2] = i[2]
        a[0,1,1] = i[3]
        a[1,0,1] = i[3]
        a[1,1,0] = i[3]
        a[0,0,1] = i[4]
        a[0,1,0] = i[4]
        a[1,0,0] = i[4]
        a[0,0,2] = i[5]
        a[0,2,0] = i[5]
        a[2,0,0] = i[5]
        a[0,2,2] = i[6]
        a[2,0,2] = i[6]
        a[2,2,0] = i[6]
        a[1,2,2] = i[7]
        a[2,1,2] = i[7]
        a[2,2,1] = i[7]
        a[1,1,2] = i[8]
        a[1,2,1] = i[8]
        a[2,1,1] = i[8]
        a[0,1,2] = i[9]
        a[0,2,1] = i[9]
        a[1,0,2] = i[9]
        a[1,2,0] = i[9]
        a[2,0,1] = i[9]
        a[2,1,0] = i[9]
        for i in range(3):
          for j in range(3):
            for k in range(3):
              b[j,k,i] = 0.0
              for l in range(3):
                b[j,k,i] = b[j,k,i] + a[j,k,l]*rot[i,l]
        for i in range(3):
          for j in range(3):
            for k in range(3):
              a[i,j,k] = 0.0
              for l in range(3):
                a[i,j,k] = a[i,j,k] + b[i,l,k]*rot[j,l]
        for i in range(3):
          for j in range(3):
            for k in range(3):
              b[i,j,k] = 0.0
              for l in range(3):
                b[i,j,k] = b[i,j,k] + a[l,j,k]*rot[i,l]
        c = zeros((10,),Float)
        c[0] = b[0,0,0]
        c[1] = b[1,1,1]
        c[2] = b[2,2,2]
        c[3] = b[0,1,1]
        c[4] = b[0,0,1]
        c[5] = b[0,0,2]
        c[6] = b[0,2,2]
        c[7] = b[1,2,2]
        c[8] = b[1,1,2]
        c[9] = b[0,1,2]
        octup.append(c)
    return array(octup)
