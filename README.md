# README

This is the Python `pymolecule` module originally written by Karol M.
Langner under the supervision of prof. W. A. Sokalski, implementing the
calculations of molecular electrostatic potentials and fields
approximated by Cumulative Atomic Multipole Moments series expansion.
This module was used for several publications listed on the [CAMM
page](https://camm.pwr.edu.pl/CAMM).

### Installation ###

Requirements:

* Python 3
* NumPy
* SciPy

The module uses distutils, so the standard procedure of building and
installing the module can be:

    git clone git@bitbucket.org:mmqc/pymolecule.git
    cd pymolecule
    python setup.py build
    sudo python setup.py install --prefix=/usr/local/bin

However, to make it a little easier, there is also a `Makefile` so the
last two lines can be replaced with:

    make build
    sudo make install

The command `make` will list the available targets.

<!--
vim: spelllang=en:et:ts=4
-->

