project('pymolecule', 'c',
  version: files('VERSION'),
  meson_version: '>=1.1.0')
add_languages('fortran', native: false)

py = import('python').find_installation(pure: false)
py_dep = py.dependency()

numpy_inc = run_command(py, ['-c', 'import numpy; print(numpy.get_include())'],
  check: true).stdout().strip()
f2py_inc = run_command(py, ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'],
  check: true).stdout().strip()
# Passed as plain -I flags: include_directories() refuses absolute paths that
# lie inside the source tree, e.g. a venv created in the project directory.
inc_args = ['-I' + numpy_inc, '-I' + f2py_inc]

# Pure Python sources, installed as the `pymolecule` package
py.install_sources(
  'src/__def__.py', 'src/__init__.py', 'src/cli.py', 'src/coor.py',
  'src/field.py', 'src/iogamess.py', 'src/iopdb.py', 'src/iopycamm.py',
  'src/ioxml.py', 'src/ioxyz.py', 'src/multipoles.py', 'src/xml_func.py',
  subdir: 'pymolecule')

# Fortran extensions wrapped with f2py
foreach name : ['fcoor', 'fmultipoles', 'ffield']
  wrapped = custom_target(name + '_f2py',
    input: 'lib/' + name + '.f',
    output: name + 'module.c',
    command: [py, '-m', 'numpy.f2py', '@INPUT@', '-m', name, '--lower',
              '--build-dir', '@OUTDIR@'])
  py.extension_module(name,
    ['lib/' + name + '.f', wrapped, f2py_inc / 'fortranobject.c'],
    c_args: inc_args,
    dependencies: py_dep,
    install: true,
    subdir: 'pymolecule')
endforeach

# Data files
install_subdir('molecules', install_dir: py.get_install_dir() / 'pymolecule')
install_subdir('dtd', install_dir: py.get_install_dir() / 'pymolecule')
