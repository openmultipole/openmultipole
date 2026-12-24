from sys import stdin, stdout
from codecs import getdecoder, getencoder
from xml.dom.minidom import getDOMImplementation, parse
from numpy import array

from .__def__ import join
from .coor import CoordinateCount2Symbols, Symbols2CoordinateCount
from .iogamess import GAMESS, GAMESSProperties, GAMESSProperty2String, GAMESSPointDelimiter
from .xml_func import GetChildWithID, GetTextValue, RemoveWhiteSpaceFromElement

# Covnersions of properties to XML tag names and contents.
MoleculeTags = {'PyMolecule':   [ 'atoms', 'units' ],
                'PyMultipoles': [ 'atoms', 'units', 'CAMMmap' ]}
AtomTags = {'PyMolecule':   [ 'element', 'nuclear', 'coordinates', 'charge' ],
            'PyMultipoles': [ 'element', 'nuclear', 'coordinates', 'charge', 'CAMM' ]}
Tag2Property = {
  'atoms':        'N',
  'units':        'units',
  'CAMMmap':      'CAMMmap',
  'element':      'elements',
  'nuclear':      'nuclear',
  'coordinates':  'coor',
  'charge':       'q',
  'CAMM':         'CAMM' }
MoleculeProperty2String = {
  'atoms':       lambda mol: str(mol.N),
  'units':       lambda mol: mol.units,
  'CAMMmap':     lambda mol: join([CoordinateCount2Symbols(m) for m in mol.CAMMmap], ' ') }
AtomProperty2String = {
  'element':     lambda mol, i: mol.elements[i],
  'nuclear':     lambda mol, i: "%.1f" %mol.nuclear[i],
  'coordinates': lambda mol, i: join([str("%.6f" %mol.coor[i][j]) for j in range(3)], ' '),
  'charge':      lambda mol, i: "%.6e" %mol.q[i],
  'CAMM':        lambda mol, i: join([str("%.6f" %mol.CAMM[i][j]) for j in range(len(mol.CAMM[i]))], ' ') }
String2MoleculeProperty = {
  'atoms':       lambda s: int(s),
  'units':       lambda s: s,
  'CAMMmap':     lambda s: [Symbols2CoordinateCount(sym) for sym in ['']+s.split()] }
Strings2AtomProperties = {
  'element':     lambda a: a,
  'nuclear':     lambda a: [round(float(x)) for x in a],
  'coordinates': lambda a: array([[float(x) for x in line.split()] for line in a]),
  'charge':      lambda a: array([float(x) for x in a]),
  'CAMM':        lambda a: array([[float(x) for x in line.split()] for line in a]) }

      
def loadXML(mol, filename):
  """ loadXML(mol, filename)
      Loads the contents of filename in XML format into PyMolecule object mol. """
  mxml = MoleculeXML(filename, sourcetype="XML")
  mxml.tomol(mol)
  del mxml

def saveXML(mol, filename):
  """ saveXML(mol, filename)
      Saves the contents of PyMolecule object mol in XML format in filename. """
  mxml = MoleculeXML(source=mol, sourcetype='PyMolecule')
  open(filename, 'w').write(mxml.toxml())
  del mxml

        
class MoleculeXML:
        
  def __init__(self, source, sourcetype, tagname='molecule'):
    # Initiate the DOM object and document element
    self.dom = getDOMImplementation().createDocument(None, tagname, None)
    self.molecule = self.dom.documentElement
    # Detect encoding used
    self.decoder = getdecoder(stdin.encoding)
    self.encoder = getencoder(stdout.encoding)
    self.decode = lambda s: self.decoder(s)[0]
    self.encode = lambda s: self.encoder(s)[0]
    # Choose method to load data
    if sourcetype == "PyMolecule":
      self.LoadObject(source)
    elif sourcetype == "XML":
      self.LoadXML(source)
    # Update bindings, etc.
    self.__update__()
    
  def __update__(self):
    # Bind the document element, atom list
    self.molecule = self.dom.documentElement
    self.atoms = self.molecule.getElementsByTagName('atom')
    # Remove white space everywhere
    self.RemoveWhiteSpace()
    
  def RemoveWhiteSpace(self):
    """ MoleculeXML.RemoveWhiteSpace()
        Removes whitespace from all elements in DOM. """
    RemoveWhiteSpaceFromElement(self.molecule)
          
  def toxml(self):
    """ MoleculeXML.toxml()
        Returns formatted XML for the DOM. Currently adds indentation up to three levels. """
    self.__update__()
    nl = self.dom.createTextNode("\n")
    nl1 = self.dom.createTextNode("\n ")
    nl2 = self.dom.createTextNode("\n  ")
    nl3 = self.dom.createTextNode("\n   ")
    N = len(self.molecule.childNodes)
    for i in range(N):
      el = self.molecule.childNodes[N-i-1]
      if el.nodeType == el.ELEMENT_NODE:
        self.molecule.insertBefore(nl1.cloneNode(True), el)
      n = len(el.childNodes)
      for i in range(n):
        node = el.childNodes[n-i-1]
        if node.nodeType != node.TEXT_NODE:
         el.insertBefore(nl2.cloneNode(True), node)
        nn = len(node.childNodes)
        for ii in range(nn):
          subnode = node.childNodes[nn-ii-1]
          if subnode.nodeType != node.TEXT_NODE:
            node.insertBefore(nl3.cloneNode(True), subnode)
        if nn > 1:
          node.appendChild(nl2.cloneNode(True))
      if n > 1:
        el.appendChild(nl1.cloneNode(True))
    self.molecule.appendChild(nl.cloneNode(True))
    return self.dom.toxml(encoding=self.dom.encoding)
    self.__update__()
    
  def tomol(self, mol):
    """ MoleculeXML.tomol(mol)
        Loads molecule properties into mol from the DOM. """
    for tag in MoleculeTags[mol.__type__]:
      prop = String2MoleculeProperty.get(tag)(GetTextValue(self.molecule, tag))
      if prop:
        setattr(mol, Tag2Property[tag], prop)
    if not hasattr(mol, 'N'):
      setattr(mol, 'N', len(self.atoms))
    for tag in AtomTags[mol.__type__]:
      prop = [GetTextValue(GetChildWithID(self.molecule, 'atom', i+1), tag) for i in range(mol.N)]
      if prop.count(None) == 0:
        setattr(mol, Tag2Property[tag], Strings2AtomProperties[tag](prop))
      elif prop.count(None) == len(prop):
        pass
      else:
        print("Warning! Only some atoms have the %s tag" %tag)
    if len(self.molecule.getElementsByTagName('GAMESS')) != 0:
      setattr(mol, 'GAMESS', GAMESS(XMLparent=self.molecule.getElementsByTagName('GAMESS')[0])) 
    
  def TextElement(self, name, text, attr={}):
    """ MoleculeXML.TextElement(name, text, attr)
        Returns an element with a text node inside, with the added attributes found in the dictionary attr. """
    el = self.dom.createElement(name)
    txt = self.dom.createTextNode(text)
    el.appendChild(txt)
    for key in attr.keys():
      el.setAttribute(key, attr[key])
    return el
    
  def GetAtomWithID(self, ID):
    """ MoleculeXML.GetAtomWithID(ID)
        Returns the atom element with the given ID. """
    return GetChildWithID(self.molecule, 'atom', ID)
  
  def LoadObject(self, mol, GAMESSFull=True):
    """ MoleculeXML.LoadPyMolecule(mol)
        Loads the properties in mol into XML elements in the DOM. """
    for prop in MoleculeTags[mol.__type__]:
      if hasattr(mol, Tag2Property[prop]):
        text = MoleculeProperty2String[prop](mol)
        self.molecule.appendChild(self.TextElement(name=prop, text=text))
    for i in range(mol.N):
      atom = self.dom.createElement('atom')
      atom.setAttribute('id', str(i+1))
      for prop in AtomTags[mol.__type__]:
        if hasattr(mol, Tag2Property[prop]):
          text=AtomProperty2String[prop](mol,i)
          atom.appendChild(self.TextElement(name=prop, text=text))
      self.molecule.appendChild(atom)
    if hasattr(mol, 'GAMESS'):
      GAMESS = self.dom.createElement('GAMESS')
      if GAMESSFull:
        for prop in MoleculeTags[mol.__type__]+AtomTags[mol.__type__]:
          if hasattr(mol.GAMESS, Tag2Property[prop]):
            text = GAMESSProperty2String[prop](mol.GAMESS)
            GAMESS.appendChild(self.TextElement(name=prop, text=text))
      for key in GAMESSProperties[mol.__type__]:
        if hasattr(mol.GAMESS, key):
          if (type(getattr(mol.GAMESS, key)) == type([])):
            text = join([str(v) for v in getattr(mol.GAMESS, key)], GAMESSPointDelimiter)
          else:
            text = str(getattr(mol.GAMESS, key))
          GAMESS.appendChild(self.TextElement(name=key, text=text))
      options = self.dom.createElement('options')
      for opt in mol.GAMESS.options.keys():
        group = self.dom.createElement(opt)
        for key in mol.GAMESS.options[opt].keys():
          text = mol.GAMESS.options[opt][key]
          group.appendChild(self.TextElement(name=key, text=text))
        options.appendChild(group)
      GAMESS.appendChild(options)
      if hasattr(mol.GAMESS, 'EDS'):
        EDS = self.dom.createElement('EDS')
        for key in mol.GAMESS.EDS.keys():
          text = join([str(v) for v in mol.GAMESS.EDS[key]], GAMESSPointDelimiter)
          EDS.appendChild(self.TextElement(name=key, text=text))
        GAMESS.appendChild(EDS)          
      self.molecule.appendChild(GAMESS)

  def LoadXML(self, filename):
    """ MoleculeXML.LoadXML(filename)
        Loads the contents of filename into the DOM. """
    self.dom = parse(filename)
    self.__update__()
      
    
