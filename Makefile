
CC      = g++
CFLAGS  = -std=c++11 -O3

LIBPATH = $(BOOSTPATH) $(CUBAPATH) $(INCLUDEPATH) $(TOOLSPATH)
BOOSTPATH = -I/usr/local/lib/boost_1_68_0/ -I/nvme/aravenni/lib/boost_1_68_0/ 
CUBAPATH = -I/usr/local/lib/Cuba-4.2/ -L/usr/local/lib/Cuba-4.2/ \
           -I/nvme/aravenni/lib/Cuba-4.2 -L/nvme/aravenni/lib/Cuba-4.2 \
           -I/nvme/scratch/aravenni/lib/Cuba-4.2 -L/nvme/scratch/aravenni/lib/Cuba-4.2 \
           -I/nvme1/scratch/aravenni/lib/Cuba-4.2 -L/nvme1/scratch/aravenni/lib/Cuba-4.2 -lcuba

INCLUDEPATH = -I ./Include/
TOOLSPATH = -I ./Tools/

OPENMP  = -fopenmp

TARGET  = DCcalc
OBJS    = Source/setupfunctions.cpp 		\
          Source/DCfunctions.cpp 			\
          Source/GenericFunctions.cpp 		\
          Source/runmodes.cpp 				\
          Source/InterpolateTables.cpp		\
          Tools/adaptivesampling.cpp 		\
          Tools/parser.cpp 					\
          Tools/TrilinearInterpolation.cpp	\
          Tools/Patterson.cpp

$(TARGET) : main.cpp $(OBJS) Include/DCpack.h
	$(CC) -o $@ $< $(OBJS) $(CFLAGS) $(OPENMP) $(FFLAGS) $(LIBPATH)
	
clean:
	rm -f *.o *.mod *~
	rm -f DCcalc

# Standalone mixing matrix checks only need a C++11 compiler.
.PHONY: check-mixing
check-mixing:
	@set -e; work=$$(mktemp -d); \
	trap 'rm -f "$$work/mixing.o" "$$work/check"; rmdir "$$work"' EXIT; \
	$(CC) $(CFLAGS) $(INCLUDEPATH) -c Source/DC_mixing_matrix.cpp -o "$$work/mixing.o"; \
	for test in check_DC_mixing_matrix check_DC_operator; do \
	    $(CC) $(CFLAGS) $(INCLUDEPATH) Examples/$$test.cpp "$$work/mixing.o" -o "$$work/check"; \
	    "$$work/check"; \
	done

# Python bindings use the standalone mixing matrix. Prefer an active virtual environment.
PYTHON ?= $(if $(VIRTUAL_ENV),$(VIRTUAL_ENV)/bin/python,$(or $(wildcard /opt/homebrew/bin/python3),python3))
JUPYTER ?= $(if $(VIRTUAL_ENV),$(VIRTUAL_ENV)/bin/jupyter-lab,$(or $(wildcard /opt/homebrew/bin/jupyter-lab),jupyter-lab))

.PHONY: py check-python notebook
py:
	cd Python && "$(PYTHON)" setup.py build_ext --inplace

check-python: py
	cd Python && "$(PYTHON)" -m unittest discover -s tests -v

notebook: py
	cd Python && PYTHONPATH="$$PWD$${PYTHONPATH:+:$$PYTHONPATH}" "$(JUPYTER)" notebooks/DCpack_examples.ipynb
