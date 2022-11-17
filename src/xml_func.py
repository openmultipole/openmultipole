def GetChildWithID(parent, tag, ID):
  """ GetChileWithID(parent, tag, ID)
      Returns child node of parent called tag with ID. """
  el = None
  for child in parent.getElementsByTagName(tag):
    if child.getAttribute("id") == str(ID):
      el = child
  return el

def GetTextValue(el, tag):
  """ GetTextValue(el, tag)
      Returns the contents of tag in XML element el, assuming there is one such tag. """
  try:
    d = el.getElementsByTagName(tag)
    return el.getElementsByTagName(tag)[0].childNodes[0].nodeValue
  except:
    return None
    
def RemoveWhiteSpaceFromElement(element):
  """ RemoveWhiteSpaceFromElement(element)
      Removes all child nodes in element that contain white space. """
  for subelement in element.childNodes:
    if subelement.nodeType == subelement.TEXT_NODE:
      if subelement.nodeValue.strip() == '':
        element.removeChild(subelement)
      else:
        subelement.nodeValue = subelement.nodeValue.strip()
    else:
      RemoveWhiteSpaceFromElement(subelement)
