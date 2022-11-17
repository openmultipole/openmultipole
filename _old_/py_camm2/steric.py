from Numeric import sqrt, dot, array

# Some van der Waals radii, in bohrs
Waals = {
	'H':2.26843,
	'C':3.21361,
	'N':2.83554,
	'O':2.64650,
	'P':3.59168,
	'S':3.49716
}

Tolerance = 1.00
B2A = 0.529177
A2B = 1.8897

import fsteric

def Contact(a,b,Tol=Tolerance):
  r1 = array(map(lambda i: Waals[i], a.elements))*Tol
  r2 = array(map(lambda i: Waals[i], b.elements))*Tol
  return fsteric.contact(a.coor, b.coor, r1, r2)
"""
	Found = 0
	for i in range(a.N):
		for j in range(b.N):
			ra = Waals[a.elements[i]]
			rb = Waals[b.elements[j]]
			dTol = Tol*(ra+rb)
			pa = a.coord[i]	# <-- tu sa wspolrzedne
			pb = b.coord[j]
			dr = pa-pb
			d2 = dot(dr,dr)
			if d2 < dTol*dTol:
				#print i,a.elements[i], j,b.elements[j], d
				return 1
	return 0
"""				
