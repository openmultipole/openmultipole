from Numeric import array
from LinearAlgebra import linear_least_squares

def FitPlaneX(coords):
	X, Y = [], []
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		X.append([1,y,z])
		Y.append(x)
	X, Y = array(X), array(Y)
	fit = linear_least_squares(X,Y)
	a, b, c = fit[0][0], fit[0][1], fit[0][2]
	devx, devy, devz = 0, 0, 0
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		xfit, yfit, zfit = a+b*y+c*z, (x-c*z-a)/b, (x-b*y-a)/c
		dx, dy, dz = xfit-x, yfit-y, zfit-z
		devx, devy, devz = devx + abs(dx), devy + abs(dy), devz + abs(dz)
	devx, devy, devz = devx/len(coords), devy/len(coords), devz/len(coords),
	return [a,b,c], [devx,devy,devz]

def FitPlaneY(coords):
	X, Y = [], []
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		X.append([x,1,z])
		Y.append(y)
	X, Y = array(X), array(Y)
	fit = linear_least_squares(X,Y)
	a, b, c = fit[0][0], fit[0][1], fit[0][2]
	devx, devy, devz = 0, 0, 0
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		xfit, yfit, zfit = (y-c*z-b)/a, a*x+b*c*z, (y-c*z-b)/c
		dx, dy, dz = xfit-x, yfit-y, zfit-z
		devx, devy, devz = devx + abs(dx), devy + abs(dy), devz + abs(dz)
	devx, devy, devz = devx/len(coords), devy/len(coords), devz/len(coords),
	return [a,b,c], [devx,devy,devz]
	
def FitPlaneZ(coords):
	X, Y = [], []
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		X.append([x,y,1])
		Y.append(z)
	X, Y = array(X), array(Y)
	fit = linear_least_squares(X,Y)
	a, b, c = fit[0][0], fit[0][1], fit[0][2]
	devx, devy, devz = 0, 0, 0
	for coord in coords:
		x, y, z = coord[0], coord[1], coord[2]
		xfit, yfit, zfit = (z-b*y-c)/a, (z-a*x-c)/b, a*x+b*y+c
		dx, dy, dz = xfit-x, yfit-y, zfit-z
		devx, devy, devz = devx + abs(dx), devy + abs(dy), devz + abs(dz)
	devx, devy, devz = devx/len(coords), devy/len(coords), devz/len(coords),
	return [a,b,c], [devx,devy,devz]
