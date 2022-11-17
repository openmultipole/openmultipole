LIBDIR=$(wildcard build/lib.*)
.PHONY: test clean

$LIBDIR/camm.so: $(wildcard *.f) camm.pfp camm.pyf
	pyfort camm

test: $LIBDIR/camm.so
	python test.py

clean:
	rm -rf build camm.txt so_locations
