from Numeric import array, dot, sort

class NewMol:
	pass

def MakeDistanceVectorMatrix(mol):
	mol.dist_vect = []
	for i in range(mol.N):
		R = []
		for j in range(mol.N):
			dR = mol.coord[j] - mol.coord[i]
			R.append(dR)
		mol.dist_vect.append(R)
	mol.dist_vect = array(mol.dist_vect)
	
def MakeDistanceMatrix(mol):
	try:
		mol.dist_vect = mol.dist_vect
	except:
		MakeDistanceVectorMatrix(mol)
	mol.dist = []
	for i in range(mol.N):
		dist = []
		for j in range(mol.N):
			R = mol.dist_vect[i,j]
			d = dot(R,R)
			dist.append(d)
		mol.dist.append(dist)
	mol.dist = array(mol.dist)
			
def FindNearestAtom(mol,i):
	try:
		MakeDistanceMatrix(mol)
	except:
		MakeDistanceVectorMatrix(mol)
		MakeDistanceMatrix(mol)
	j = 1
	n = mol.dist[i].tolist().index(sort(mol.dist[i])[j])
	while mol.elements[n].count('-') <> 0:
		j = j + 1
		n = mol.dist[i].tolist().index(sort(mol.dist[i])[j])
	return n

def AddSingle(mol,j,i):
	try:
		MakeDistanceMatrix(mol)
	except:
		MakeDistanceVectorMatrix(mol)
		MakeDistanceMatrix(mol)
	
	newmol = NewMol()

	newmol.N = mol.N-1
	newmol.elements = []
	newmol.coord = []
	newmol.q = []
	newmol.dipol = []
	newmol.quad = []
	for k in range(mol.N):
		if k <> j:
			newmol.coord.append(mol.coord[k])
			newmol.elements.append(mol.elements[k])
			newmol.q.append(mol.q[k])
			newmol.dipol.append(mol.dipol[k])
			newmol.quad.append(mol.quad[k])

	if i > j:
		i = i - 1

	newmol.q[i] = newmol.q[i] + mol.q[j]
	newmol.dipol[i][0] = newmol.dipol[i][0] + mol.q[j]*mol.dist_vect[j][i][0] + mol.dipol[j][0]
	newmol.dipol[i][1] = newmol.dipol[i][1] + mol.q[j]*mol.dist_vect[j][i][1] + mol.dipol[j][1]
	newmol.dipol[i][2] = newmol.dipol[i][2] + mol.q[j]*mol.dist_vect[j][i][2] + mol.dipol[j][2]
	newmol.quad[i][0] = mol.quad[i][0] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][0] + mol.dipol[j][0] + mol.dipol[j][0] + mol.quad[j][0]
	newmol.quad[i][1] = mol.quad[i][1] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][1] + mol.dipol[j][1] + mol.dipol[j][1] + mol.quad[j][1]
	newmol.quad[i][2] = mol.quad[i][2] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][2] + mol.dipol[j][2] + mol.dipol[j][2] + mol.quad[j][2]
	newmol.quad[i][3] = mol.quad[i][3] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][1] + mol.dipol[j][0] + mol.dipol[j][1] + mol.quad[j][3]
	newmol.quad[i][4] = mol.quad[i][4] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][2] + mol.dipol[j][0] + mol.dipol[j][2] + mol.quad[j][4]
	newmol.quad[i][5] = mol.quad[i][5] + mol.q[j]*mol.dist_vect[j][i][0]*mol.dist_vect[j][i][2] + mol.dipol[j][1] + mol.dipol[j][2] + mol.quad[j][5]

	newmol.coord = array(newmol.coord)
	newmol.q = array(newmol.q)
	newmol.dipol = array(newmol.dipol)
	newmol.quad = array(newmol.quad)
	return newmol

def UnsplitAllBonds(mol):
	j = 0
	for i in range(mol.N):
		if mol.elements[i-j].count('-') <> 0:
			mol = AddSingle(mol,i-j,FindNearestAtom(mol,i-j))
			print mol.dipol
			j = j + 1
	return mol
