from os.path import exists
from .__def__ import join
from copy import deepcopy
from numpy import array

from .coor import CoordinateCount2Symbols, Symbols2CoordinateCount
from .iopycamm import loadPYCAMM
from .xml_func import GetTextValue


GAMESSPointDelimiter = ';'
GAMESSGenericProperties = ['filename', 'runtitle', 'symmetry', 'charge', 'multiplicity', 'electrons', 'shells', 'gaussian', 'energy_RHF', 'energy_MP2', 'memory', 'cputime', 'date']
GAMESSProperties = { 'PyMolecule':   GAMESSGenericProperties,
                     'PyMultipoles': GAMESSGenericProperties }
GAMESSPropertyGrep = {
  'runtitle':     'RUN TITLE',
  'symmetry':     'THE POINT GROUP OF THE MOLECULE IS',
  'charge':       'CHARGE OF',
  'multiplicity': 'SPIN MULTIPLICITY',
# Phrase "NUMBER OF ELECTRONS" appears only once if the calculation does
# not use effective core potentials; otherwise, there are three such
# lines and only one is properly matched, the other raising exceptions.
# The two added spaces ensure that the same line is matched in both ECP
# and regular jobs to prevent the crash, but it is not necessary
# correct. In ECP jobs, the core electrons are removed and the remaining
# ones are reported not in this line, but in "NUMBER OF ELECTRONS KEPT ...".
# However, this property does not seem to be used and serves only
# informational purpose, so it should be OK.
# 2021.07.15 PK
  'electrons':    'NUMBER OF ELECTRONS  ',
  'shells':       'BASIS SET SHELLS',
  'gaussian':     'CARTESIAN GAUSSIAN BASIS FUNCTIONS',
  'memory':       'DYNAMIC MEMORY USED',
  'cputime':     'EXECUTION OF GAMESS TERMINATED NORMALLY',
  'date':         'EXECUTION OF GAMESS TERMINATED NORMALLY',
  'energy_RHF':   'FINAL RHF ENERGY',
  'energy_MP2':   'RESULTS OF MOLLER-PLESSET 2ND ORDER CORRECTION' }
GAMESSLines2Property = {
  'runtitle':     lambda lines, i: lines[i+2].strip(),
  'symmetry':     lambda lines, i: lines[i][35:].strip(),
  'charge':       lambda lines, i: int(lines[i].split('=')[1]),
  'multiplicity': lambda lines, i: int(lines[i].split('=')[1]),
  'electrons':    lambda lines, i: int(lines[i].split('=')[1]),
  'shells':       lambda lines, i: int(lines[i].split('=')[1]),
  'gaussian':     lambda lines, i: int(lines[i].split('=')[1]),
  'memory':       lambda lines, i: lines[i].split()[0] + ' Words',
  'date':         lambda lines, i: join((lines[i][41:][:10]+' '+lines[i][41:].split()[4]).split(), ' '),
  'cputime':      lambda lines, i: float(lines[i-3].split()[9]),
  'energy_RHF':   lambda lines, i: float(lines[i].split()[4]),
  'energy_MP2':   lambda lines, i: float(lines[i+4].split('=')[1].strip()) }
GAMESSProperty2String = {
  'units':        lambda gms: gms.units,
  'atoms':        lambda gms: join([str(n) for n in gms.N], GAMESSPointDelimiter),
  'element':      lambda gms: join([join(elements) for elements in gms.elements], GAMESSPointDelimiter),
  'nuclear':      lambda gms: join([join(["%.1f" %n for n in nuclear]) for nuclear in gms.nuclear], GAMESSPointDelimiter),
  'coordinates':  lambda gms: join([join([join(["%.6f" %x for x in coor]) for coor in coors]) for coors in gms.coor], GAMESSPointDelimiter),
  'charge':       lambda gms: join([join(["%.6e" %n for n in charges]) for charges in gms.nuclear], GAMESSPointDelimiter),
  'CAMMmap':      lambda gms: join([join([CoordinateCount2Symbols(m) for m in CAMMmap]) for CAMMmap in gms.CAMMmap], GAMESSPointDelimiter),
  'CAMM':         lambda gms: join([join([join([str("%.6f" %gms.CAMM[n][i][j]) for j in range(len(gms.CAMM[n][i]))]) for i in range(len(gms.CAMM[n]))]) for n in range(len(gms.CAMM))], GAMESSPointDelimiter) }
GAMESSString2Property = { }
EDSPropertyGrep = {
  'EDS_SCFHL'    : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCFel'    : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCFmtp'   : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCFpen'   : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCFex'    : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCFdel'   : 'SCF INTERACTION ENERGY TERMS',
  'EDS_SCF'      : 'SCF INTERACTION ENERGY TERMS',
  'EDS_MP2corr'  : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2el'    : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2mtp'   : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2pen'   : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2disp'  : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2exdel' : 'MP2 INTERACTION ENERGY TERMS',
  'EDS_MP2'      : 'MP2 INTERACTION ENERGY TERMS' }
EDSLines2Property = {
  'EDS_SCFHL'    : lambda lines, i: float(lines[i+2].split()[2]),
  'EDS_SCFel'    : lambda lines, i: float(lines[i+3].split()[3]),
  'EDS_SCFmtp'   : lambda lines, i: float(lines[i+4].split()[4]),
  'EDS_SCFpen'   : lambda lines, i: float(lines[i+5].split()[4]),
  'EDS_SCFex'    : lambda lines, i: float(lines[i+6].split()[3]),
  'EDS_SCFdel'   : lambda lines, i: float(lines[i+7].split()[2]),
  'EDS_SCF'      : lambda lines, i: float(lines[i+8].split()[2]),
  'EDS_MP2corr'  : lambda lines, i: float(lines[i+2].split()[2]),
  'EDS_MP2el'    : lambda lines, i: float(lines[i+3].split()[3]),
  'EDS_MP2mtp'   : lambda lines, i: float(lines[i+4].split()[4]),
  'EDS_MP2pen'   : lambda lines, i: float(lines[i+5].split()[4]),
  'EDS_MP2disp'  : lambda lines, i: float(lines[i+6].split()[3]),
  'EDS_MP2exdel' : lambda lines, i: float(lines[i+7].split()[3]),
  'EDS_MP2'      : lambda lines, i: float(lines[i+8].split()[2]) }
      
                
def loadGAMESS(mol, filename, overwrite=True):
  """ Load the contents of a GAMESS output file to mol.
      If multiple points are read from the output file, the last one is copied by default."""
  mol.GAMESS = GAMESS(filename)
  for prop in ['units', 'N', 'elements', 'nuclear', 'coor']:
    if hasattr(mol.GAMESS, prop) and (not hasattr(mol, prop) or overwrite):
      setattr(mol, prop, getattr(mol.GAMESS, prop)[mol.GAMESS.points-1])
  if mol.__type__ == 'PyMultipoles':
    loadPYCAMM(GAMESS, filename, asarray=True)
    for prop in ['CAMM', 'CAMMmap']:
      if hasattr(mol.GAMESS, prop) and (not hasattr(mol, prop) or overwrite):
        setattr(mol, prop, getattr(mol.GAMESS, prop)[len(mol.GAMESS.Ncenters)-1])
        #setattr(mol, prop, getattr(mol.GAMESS, prop))
    
class GAMESS:
  
  def __init__(self, filename=None, filetype=None, XMLparent=None):
    if filename:
      if exists(filename):
        self.LoadGAMESS(filename)
        self.filename = filename
      else:
        print("File %s not found." %filename)
    if XMLparent:
      self.LoadXML(XMLparent=XMLparent)
      
  def LoadGAMESS(self, filename):
    self.units = 'atomic'
    lines = open(filename, 'r').readlines()
    self.options = {}
    group = None
    self.elements = []
    self.nuclear = []
    self.coor = []
    self.N = []
    for il in range(len(lines)):
      line = lines[il]
      if line[1:11] == "INPUT CARD":
        linen = line[11:].split()
        for i in range(len(linen)-1,0,-1):
          if (linen[i].count('=') > 0) and (linen[i] != '='):
            s = linen.pop(i).split('=')
            if s[1] != '':
              linen.insert(i, s[1])
            linen.insert(i, '=')
            if s[0] != '':
              linen.insert(i, s[0])
        for i in range(len(linen)):
          s = linen[i]
          if s[0] == '$':
            if s[1:] == 'end':
              self.options[group] = options
              group = None
            else:
              options = {}
              group = s[1:].lower()
          if s == '=':
            key = linen[i-1].lower()
            value = linen[i+1].lower()
            if key[len(key)-3:] == '(1)':
              key = key[:len(key)-3]
            options[key] = value
      if (len(line.split()) == 4) and (line.split()[0] == 'ATOM') and (line.split()[2] == 'COORDINATES'):
        n = il+2
        elements = []
        nuclear = []
        coor = []
        while len(lines[n].split()) == 5:
          elements.append(lines[n].split()[0])
          nuclear.append(float(lines[n].split()[1]))
          coor.append([float(lines[n].split()[i]) for i in range(2,5)])
          n += 1
        self.N.append(len(elements))
        self.coor.append(array(coor))
        self.elements.append(elements)
        self.nuclear.append(nuclear)
      for prop in GAMESSPropertyGrep.keys():
        if line.count(GAMESSPropertyGrep[prop]) > 0:
          if not hasattr(self, prop):
            setattr(self, prop, [])
          getattr(self, prop).append(GAMESSLines2Property[prop](lines, il))
      if self.options.get('contrl',{}).get('runtyp') == 'scfeds':
        if not hasattr(self, 'EDS'):
          setattr(self, 'EDS', {})
        for prop in EDSPropertyGrep.keys():
          if line.count(EDSPropertyGrep[prop]) > 0:
            if not prop in self.EDS.keys():
              self.EDS[prop] = []
            self.EDS[prop].append(EDSLines2Property[prop](lines, il))
    self.points = len(self.N)

  def LoadXML(self, filename=None, XMLparent=None):
    if XMLparent:
      for prop in GAMESSGenericProperties:
        if len(XMLparent.getElementsByTagName(prop)) != 0:
          setattr(self, prop, GetTextValue(XMLparent, prop))
#        if len(XMLparent.getElementsByTagName('options')) != 0:
#          setattr(self, 'options', {})
#          for i in range(len(XMLparent.getElementsByTagName('options')[0].childNodes)):
#            name = XMLparent.getElementsByTagName('options')[0].childNodes[i].nodeName
#            value = GetTextValue(XMLparent.getElementsByTagName('options')[0], name)
#            print name, value
#            self.options[name] = value
        if len(XMLparent.getElementsByTagName('EDS')) != 0:
          setattr(self, 'EDS', {})
          for key in EDSPropertyGrep.keys():
            value = GetTextValue(XMLparent.getElementsByTagName('EDS')[0], key)
            self.EDS[key] = value
          
    
      
