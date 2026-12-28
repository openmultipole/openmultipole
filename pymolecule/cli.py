from sys import argv, stdin
from os.path import exists, splitext
from . import PyMolecule
from .multipoles import PyMultipoles


def main():

  opts = {}
  for i in range(len(argv)):
    if argv[i][0] == '-':
      if len(argv) == i+1:
        print("No value given for option %s." %argv[i])
        return 1
      opts[argv[i].strip('-')] = argv[i+1]
  infiles = []
  for i in range(1,len(argv)):
    if exists(argv[i]):
      infiles.append(argv[i])

  if len(infiles) == 0:
    print("No input file(s) given.")
    return 1

  if opts.get('if') is not None:
    informat = opts['if']
  else:
    informat = None
  if opts.get('type') == 'PyMultipoles':
    Type = PyMultipoles
  else:
    Type = PyMolecule
  if opts.get('of') is not None:
    if opts['of'].upper() == 'XML':
      for infile in infiles:
        name = splitext(infile)[0]
        Type(infile, informat.upper()).save(filename=name+'.'+opts['of'], filetype=opts['of'].upper())
    else:
      print("File format %s not supprted." %opts['of'])
      return 1
  return 0


if __name__ == '__main__':
  raise SystemExit(main())
