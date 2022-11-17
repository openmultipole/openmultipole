from sys import argv

A2B = 1.890359

infile = argv[1]
outfile = argv[1]+'.pycamm'

fin = open(infile,'r')

N = int(fin.readline().strip())
fin.readline()

Elements = []
Coords = []

for i in range(N):
	line = fin.readline().split()
	Element = line[0]
	x = float(line[1])*A2B
	y = float(line[2])*A2B
	z = float(line[3])*A2B
	Elements.append(Element)
	Coords.append([x,y,z])

fin.close()

fout = open(outfile,'w')

fout.write('#N\n')
fout.write(str(N)+'\n')

fout.write('#Names\n')
for Element in Elements:
	fout.write(Element+'\n')

fout.write('#Coordinates\n')
for Coord in Coords:
	fout.write(str(Coord[0])+'\t'+str(Coord[1])+'\t'+str(Coord[2])+'\n')

fout.write('#EOF')

fout.close()
