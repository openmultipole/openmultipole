SOURCES=/home/langner/py_camm/transf.f /home/langner/py_camm/ep.f /home/langner/py_camm/ef.f /home/langner/py_camm/energy.f
libpyfort_camm.a: $(SOURCES)
	$(Pyfort_COMPILER) $(Pyfort_COMPILER_OPTIONS) -c $(SOURCES)
	ld -r -o libpyfort_camm.a *.o
clean:
	/bin/rm -f libpyfort_camm.a *.o

