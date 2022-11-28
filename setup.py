#!/usr/bin/env python3

# FIXME: see https://stackoverflow.com/questions/16981921/relative-imports-in-python-3
# Solution #3: 

import os
import sys
import tempfile
import sysconfig
from subprocess import run
from distutils.core import setup
from distutils.command.install_data import install_data

try:
  import numpy
except:
  raise ImportError("""Numerical Python extension (NumPy) is not installed.""")

__version__ = open('VERSION','r').readline().strip()


class install_so(install_data):
  def finalize_options(self):
    self.set_undefined_options('install', ('install_lib', 'install_dir'), ('root', 'root'), ('force','force'))


def build(source, name, comp):
    ''' Build extension module from processing source with f2py.'''
    from subprocess import getstatusoutput
    source_tmp = os.path.join(tempfile.mktemp()+'.f')
    if comp == 1:
      args = ' -c -m %s %s' %(name, source_tmp)
    else:
      args = ' -m %s %s' %(name, source_tmp)
    command = '%s -c "from numpy import f2py;f2py.main()" %s' %(sys.executable, args)
    open(source_tmp,'w').write(open(source,'r').read())
    s,o = getstatusoutput(command)
    try:
      os.remove(source_tmp)
    except OSError:
      pass
    return s,o

flibs = ['lib/fcoor','lib/fmultipoles','lib/ffield']
soext = sysconfig.get_config_var('EXT_SUFFIX')
if ('build' in sys.argv) or (('install' in sys.argv)
   and ([os.path.exists(flib+soext) for flib in flibs].count(False) > 0)):
  print('\nBuilding FORTRAN extensions...')
  os.chdir('lib')
  for flib in flibs:
    print('Building %s...' %flib)
    fname = os.path.basename(flib)
    s,o = build(fname+'.f', fname, 0)
    if s != 0:
      print(o)
    s,o = build(fname+'.f', fname, 1)
    if s != 0:
      print(o)
  os.chdir('..')

files_flibs = [f+soext for f in flibs]
files_molecules = ['molecules/'+ f for f in os.listdir('molecules/')]
files_dtd = ['dtd/'+ f for f in os.listdir('dtd/')]

# Create a combined change log
result = run(['git', 'log'], check=True, capture_output=True, encoding='UTF-8')
with open('Changelog','w') as clog:
    print(result.stdout, file=clog)
    print(open('change.log.old').read(), file=clog)
files_project = ['Changelog']

# Setup the pymolecule script
if (('build' in sys.argv) or ('install' in sys.argv)):
 f = open('scripts/pymolecule', 'w')
 f.write('#!'+sys.executable+'\n\n')
 f.write(open('scripts/pymolecule.py').read())
 f.close()

print('\nInstalling PyMolecule...')
setup(
  name = "pymolecule",
  version = __version__,
  author = "Karol M. Langner",
  maintainer = "Paweł Kędzierski",
  maintainer_email = "pawel.kedzierski@pwr.edu.pl",
  url = "https://camm.pwr.edu.pl/CAMM/",
  download_url = "https://camm.pwr.edu.pl/CAMM/pymolecule.tgz",
  description = "Package for working with molecule and molecular charge distribution objects defined by Cumulative Atomic Multipole Moments",
  long_description = "PyMolecule reads, manipulates, and saves molecular structure data. Supported file formats: XYZ, NXYZ. It can also parse CAMM describing the molecular charge distribution (http://doi.org/10.1016/0009-2614(83)80208-5, http://doi.org/10.1002/jcc.23326) from the GAMESS-US package",
  cmdclass = {'install_data': install_so},
  packages = ['pymolecule'],
  package_dir = {'pymolecule':'src'},
  data_files = [('pymolecule', files_flibs),
                ('pymolecule/molecules', files_molecules),
		('pymolecule/dtd', files_dtd),
		('pymolecule', files_project)],
  scripts = ['scripts/pymolecule']
)
