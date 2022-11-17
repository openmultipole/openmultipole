from os import path

try:
	from Numeric import array
except:
	raise ImportError, """Numerical Python extension (Numeric) is not installed."""

class CAMM:
	def __init__(self,infile):
		self.filename = infile
		self.name = path.splitext(path.basename(infile))[0]
		self.N = 0
		self.elements = []
		self.coord = []
		self.q = []
		self.dipol = []
		self.quad = []
		self.octup = []
		self.hexdec = []
		f = open(infile,"r")
		# read number of CAMMs
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#N":
				self.N = int(f.readline().split()[0])
			l = f.readline().strip()
		f.seek(0)
		# atom elements (or bonds)
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Names":
				for i in range(self.N):
					self.elements.append(f.readline().split()[0])
			l = f.readline().strip()
		f.seek(0)
		# CAMM coordinates
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Coordinates":
				for i in range(self.N):
					self.coord.append(map(float, f.readline().split()))
			l = f.readline().strip()
		f.seek(0)
		# CAMM charges
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Charges":
				for i in range(self.N):
					self.q.append(float(f.readline().split()[0]))
			l = f.readline().strip()
		f.seek(0)
		# CAMM dipoles
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Dipoles":
				for i in range(self.N):
					self.dipol.append(map(float,(f.readline().split())))
			l = f.readline().strip()
		f.seek(0)
		# CAMM quadrupoles
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Traceless Quadrupoles":
				for i in range(self.N):
					self.quad.append(map(float,(f.readline().split())))
			l = f.readline().strip()
		f.seek(0)
		# CAMM octupoles
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Traceless Octupoles":
				for i in range(self.N):
					self.octup.append(map(float,(f.readline().split())))
			l = f.readline().strip()
		f.seek(0)
		# CAMM hexadecapoles
		l = f.readline().strip()
		while(l <> "#EOF"):
			if l == "#Traceless Hexadecapoles":
				for i in range(self.N):
					self.hexdec.append(map(float,(f.readline().split())))
			l = f.readline().strip()
		f.close()
		# make Numeric arrays
		self.coord = array(self.coord)
		self.q = array(self.q)
		self.dipol = array(self.dipol)
		self.quad = array(self.quad)
		self.octup = array(self.octup)
		self.hexdec = array(self.hexdec)
