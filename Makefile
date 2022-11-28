# Simple Makefile added by PK 2022/11/21 to ease out testing
export SHELL := /bin/bash

.phony: help build rebuild install test_install clean

help:
	@echo "Available make targets:"
	@echo "build rebuild install test_install clean"

rebuild: clean build

build:
	@rm -f build.log
	@echo "Running: ./setup.py build >& build.log"
	@python -u setup.py build | while read line; do \
	  echo $$line; echo $$line >> build.log; \
	done

install:
	@rm -f install.log
	@echo "Running: ./setup.py install --prefix /usr/local >& install.log"
	@python -u setup.py install --prefix /usr/local | while read line; do \
	  echo $$line; echo $$line >> install.log; \
	done

test_install:
	./setup.py install --prefix `pwd`/test_install

clean:
	rm -f lib/*.so lib/fcoormodule.c lib/fmultipolesmodule.c lib/ffieldmodule.c
	rm -rf build build.log test_install install.log

# vim: noet:ts=8:spelllang=en:tw=0:wrap
