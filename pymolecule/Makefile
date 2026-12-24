# Simple Makefile to ease installation
export SHELL := /bin/bash

.PHONY: help dep wheel build install clean

help:
	@echo "Available make targets:"
	@echo "build wheel install clean"

# Build/install dependencies
dep:
	python -m pip install build 
#
# Wheel only: the sdist is made by `meson dist` from the last git commit,
# so it needs committed changes. Use `make build` or `make install` only
# after committing.
wheel: dep
	python -m build --wheel

build: dep
	python -m build --sdist

install: build
	python -m pip install .

clean:
	rm -rf build dist *.egg-info .mesonpy-*

editable:
	python -m pip install meson-python ninja numpy scipy build patchelf
	pip install --no-build-isolation -e .

# vim: noet:ts=8:spelllang=en:tw=0:wrap
