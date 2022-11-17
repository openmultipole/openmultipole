from sys import argv

A2B = 1.890359
Elements = ['H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si','P','S','Cl','Ar','K','Ca','Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge','As','Se','Br','Kr']

def camm03_2_PyCAMM(logfile,cammfile,outfile):
    # ################################
    # Get information about multipoles
    # ################################
    
    # read no. of atoms from logfile
    f = open(logfile,"r")
    while 1:
      l = f.readline().strip().split()
      try:
        if l[0] == 'NAtoms=':
          N = int(l[1])
          break
      except:
        pass
    f.close()
    
    # read atom names and coors from log file
    # angstrom -> bohr conversion takes place here
    f = open(logfile,"r")
    Anames = []
    Acoors = []
    while 1:
      if f.readline().strip() == 'Input orientation:':
        for i in range(4):
          f.readline()
        for i in range(N):
          l = f.readline().strip().split()
          Anames.append(Elements[int(l[1])-1])
          Acoors.append([float(l[3])*A2B, float(l[4])*A2B, float(l[5])*A2B])
        break;
    f.close()
    
    # read  no. of bond multipoles from camm file
    f = open(cammfile,"r")
    while 1:
      l = f.readline().strip().split()
      try:
        if l[0] == 'bond':
          N = N + 1
        if l[0] == 'MOLECULAR':
          break;
      except:
        pass
    f.close()
    
    # read bond multipole names and coors from camm file
    # they are there already in atomic units (no conversion needed)
    # names are <1>-<2>, determining atoms forming bond
    f = open(cammfile,"r")
    while 1:
      l = f.readline().strip().split()
      try:
        if l[0] == 'bond':
          Anames.append(Anames[int(l[4])-1]+'-'+Anames[int(l[6])-1])
          Acoors.append([float(l[13]),float(l[14]),float(l[15])])
        if l[0] == 'MOLECULAR':
          break;
      except:
        pass
    f.close()
    
    # read CAMM charges from camm file
    f = open(cammfile,"r")
    Aq = []
    while 1:
      if f.readline().strip() == 'ATOMIC CHARGES':
        for i in range(N):
          Aq.append(float(f.readline()[4:].strip().split()[2]))
        break
    f.close()
    
    # read CAMM dipoles from camm file
    f = open(cammfile,"r")
    Adip = []
    while 1:
      if f.readline().strip() == 'ATOMIC DIPOLES':
        for i in range(N):
          l = f.readline()[4:].strip().split()
          dip = [float(l[3]), float(l[6]), float(l[9])]
          Adip.append(dip)
        break
    f.close();
    
    # read CAMM traceless quadrupoles from camm file
    f = open(cammfile,"r")
    Aquad = []
    while 1:
      if f.readline().strip() == 'TRACELESS ATOMIC QUADRUPOLES':
        for i in range(N):
          quad = []
          l = f.readline()[4:].strip().split()
          quad.append(float(l[3]))
          quad.append(float(l[6]))
          quad.append(float(l[9]))
          l = f.readline().strip().split()
          quad.append(float(l[2]))
          quad.append(float(l[5]))
          quad.append(float(l[8]))
          Aquad.append(quad)
        break
    f.close();
    
    # read CAMM traceless octupoles from camm file
    f = open(cammfile,"r")
    Aoctup = []
    while 1:
      if f.readline().strip() == 'TRACELESS ATOMIC OCTUPOLES':
        for i in range(N):
          octup = []
          l = f.readline()[4:].strip().split()
          octup.append(float(l[3]))
          octup.append(float(l[6]))
          octup.append(float(l[9]))
          for j in range(2):
            l = f.readline().strip().split()
            octup.append(float(l[2]))
            octup.append(float(l[5]))
            octup.append(float(l[8]))
          l = f.readline().strip().split()
          octup.append(float(l[2]))
          Aoctup.append(octup)
        break
    f.close();
    
    # read CAMM traceless hexadecapoles from camm file
    f = open(cammfile,"r")
    Ahexdec = []
    while 1:
      if f.readline().strip() == 'TRACELESS ATOMIC HEXADECAPOLES':
        for i in range(N):
          hexdec = []
          l = f.readline()[4:].strip().split()
          hexdec.append(float(l[2]))
          hexdec.append(float(l[4]))
          hexdec.append(float(l[6]))
          for j in range(4):
            l = f.readline().strip().split()
            hexdec.append(float(l[1]))
            hexdec.append(float(l[3]))
            hexdec.append(float(l[5]))
          Ahexdec.append(hexdec)
        break
    f.close();
    
    # ################################
    # Write output file used by PyCAMM
    # ################################
    f = open(outfile,"w")
    
    # write number of cetners --> #N directive
    f.write("#N\n"+str(N)+"\n")
    
    # write names --> #Elements directive
    # one center per line
    f.write("#Elements\n")
    for i in Anames:
        f.write(i+"\n")
        
    # write coordinates --> #Coordinates directive
    # one center per line, order: X,Y,Z
    f.write("#Coordinates\n")
    for i in Acoors:
        l = str(i[0]) + " " + str(i[1]) + " " + str(i[2]) + "\n"
        f.write(l)
        
    # write charges --> #Charges directive
    # one center per line
    f.write("#Charges\n")
    for i in Aq:
        l = str(i) + "\n"
        f.write(l)
        
    # write dipoles --> #Dipoles directive
    # one center per line, order: X,Y,Z
    f.write("#Dipoles\n")
    for i in Adip:
        l = str(i[0]) + " " + str(i[1]) + " " + str(i[2]) + "\n"
        f.write(l)
        
    # write traceless quadrupoles --> #Quadrupoles directive
    # one center per line, order: XX,YY,ZZ,XY,XZ,YZ
    f.write("#Quadrupoles\n")
    for i in Aquad:
        l = ""
        for j in range(5):
            l = l + str(i[j]) + " "
        l = l + str(i[5]) + "\n"
        f.write(l)
        
    # write traceless octupoles --> #Octupoles directive
    # one center per line, order: XXX,YYY,ZZZ,XYY,XXY,XXZ,XZZ,YZZ,YYZ,XYZ
    f.write("#Octupoles\n")
    for i in Aoctup:
        l = ""
        for j in range(9):
            l = l + str(i[j]) + " "
        l = l + str(i[9]) + "\n"
        f.write(l)
        
    # write traceless hexadecapoles --> #Hexadecapoles directive
    # one center per line, order: XXXX,YYYY,ZZZZ,XXXY,XXXZ,YYYX,YYYZ,ZZZX,ZZZY,XXYY,XXZZ,YYZZ,XXYZ,YYXZ,ZZXY
    f.write("#Hexadecapoles\n")
    for i in Ahexdec:
        l = ""
        for j in range(14):
            l = l + str(i[j]) + " "
        l = l + str(i[14]) + "\n"
        f.write(l)
        
    # EOF directive
    f.write("#EOF")
    f.close()

logfile = argv[1]
cammfile = argv[2]
outfile = argv[3]
camm03_2_PyCAMM(logfile,cammfile,outfile)
