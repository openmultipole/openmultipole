# Project-wide parameters and data definitions

# Replacement of Python 2 "from string import join"
def join(seq, linker=' '): return linker.join(seq)

# Binomial coefficient in an array (starts from 0)
# Newton[n][m] = n!/(m!(n-m)!)
Newton = [[1],[1,1]]
for i in range(1,16):
    new = [1]
    for j in range(i):
        new.append(Newton[i][j]+Newton[i][j+1])
    new.append(1)
    Newton.append(new)

# Standardized coordinate index - sumbol conversion
coordinate2symbol = {0:'X', 1:'Y', 2:'Z'}
symbol2coordinate = {'X':0, 'Y':1, 'Z':2}

# Angstrom to bohr conversions
bohr2angs = 0.529177249
angs2bohr = 1.0/bohr2angs

# Nuclear charge dictionary for element symbols
element2nuclear = {'H':1.0, 'He':2.0, 'Li':3.0, 'Be':4.0, 'B':5.0, 'C':6.0, 'N':7.0, 'O':8.0, 'F':9.0, 'Ne':10.0, 'Na':11.0, 'Mg':12.0, 'Al':13.0, 'Si':14.0, 'P':15.0, 'S':16.0, 'Cl':17.0, 'Ar':18.0 }

# Atomic mass of most common isotopes for element numbers (0 doesn't exist)
# To be found here: http://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl
atomicmass = [0.0,  1.007825,  4.0026,   7.01600,  9.01218, 11.00931,
                   12.0,      14.00307, 15.99491, 18.99840, 19.99244,
                   22.9898,   23.98504, 26.98153, 27.97693, 30.97376,
                   31.97207,  34.96885, 39.948,   38.96371, 39.96259,
                   44.95592,  47.90,    50.9440,  51.9405,  54.9381,
                   55.9349,   58.9332,  57.9353,  62.9298,  63.9291,
                   68.9257,   73.9219,  74.9216,  79.9165,  78.9183,
                   83.9115,   84.9117,  87.9056,  89.9054,  89.9043,
                   92.9060,   97.9055,  97.0,     101.9037, 102.9048,
                   105.9032,  106.9041, 113.9036, 114.9041, 119.9022,
                   120.9038,  129.9067, 126.9044, 131.9042]

# Hartree to kcal/mol conversion
hartree2kcal = 627.499
                   
# NCAMM - number of moments in multipoles of consecutive orders
# NCAMMS - total number up to consecutive orders
NCAMM =  [1,3,6 ,10,15,21,28, 36, 45, 55, 66, 78, 91,105,120,136,153]
NCAMMS = [1,4,10,20,35,56,84,120,165,220,286,364,455,560,680,816,969]
                   
