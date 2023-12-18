# AM3 Makefile 
#
# AM3 team 2023
#######################################################################
#
# This Makefile can be used for two purposes:
# 
# (1) Run `make lib` to compile a shared library that can be imported in Python with `import am3lib`.
# 
# (2) Run `make examples_in_cpp` to compiles AM3 executables from the C++ example
# files in the `examples_in_cpp` directory.
# 
# Don't forget to set `PATH_TO_PYTHONLIB`, `PYTHONROOT` and `PYBINDROOT` to your 
# local specifications.
####################################################################### 


PATH_TO_AM3 = .

PYTHON_BASE = $(shell python -c "import sys; print(sys.base_prefix)")
PATH_TO_PYTHONLIB = $(PYTHON_BASE)/lib
PYTHONROOT = $(PYTHON_BASE)/include/python3.7m

# Compile flags, AM3 executable
CC = g++
LD = g++
CPPFLAGS = -fopenmp -O4
# The following for debugging mode
#CPPFLAGS = -fopenmp -O0 -g -std=c++11 
LDFLAGS = -lgsl -lgslcblas -lm -fopenmp

# Compiler flags, shared library
CC_SHARED = c++
CPPFLAGS_SHARED = -fPIC -fopenmp -Wall -O3 -std=c++11
# The following for debugging mode:
#CPPFLAGS_SHARED = -fPIC -std=c++11  -O0 -g 

LDFLAGS_SHARED = -fPIC -fopenmp -shared -lgsl -lgslcblas -lm -L $(PATH_TO_PYTHONLIB) 

# Linking flags for compiling shared library
INCLU = -I$(PATH_TO_AM3)/include -I$(PATH_TO_AM3)/include/libEigen -I$(PYBINDROOT) $(shell python -m pybind11 --includes)

# Linking flags for compiling AM3 executable
INCLU_SHARED = -I$(PATH_TO_AM3)/include $(shell python -m pybind11 --includes) -I$(PATH_TO_AM3)/include/libEigen

# Source and include files for AM3
SRCS = $(wildcard src/*.cc)
OBJS = $(SRCS:.cc=.o)
AM3_HEADERS = $(wildcard $(PATH_TO_AM3)include/AM3/*.h)

# Define different types of library for choice of compiler flags
LIBTYPE = SHARED

# Compile AM3 as a shared library 
TARGET_LIB = libpython/am3lib.so

lib : $(TARGET_LIB) 
	@echo "Compiled. Type:" $(LIBTYPE)

# Compile executable based on examples/AM3_main.cc and the GRB protons simple case 
main_grbprotons : AM3_main_grbprotons.exe
	@echo "Compiled. Type:" $(LIBTYPE) 

main: AM3_main.exe
	@echo "Compiled. Type:" $(LIBTYPE) 

libpython/%.o : libpython/%.cc
	$(CC_SHARED) $(CPPFLAGS_SHARED) $(INCLU_SHARED) -o $@ -c $^ $(LDFLAGS_SHARED)

examples_in_cpp/%.o : examples_in_cpp/%.cc
	$(CC) $(CPPFLAGS) $(INCLU) -c -o $@ $<

src/%.o : src/%.cc
ifeq ($(LIBTYPE),STATIC)
	@echo "Compiling AM3 executable..."
	$(CC) $(CPPFLAGS) $(INCLU) -c -o $@ $<
else ifeq ($(LIBTYPE),SHARED)
	@echo "Compiling shared AM3 library..."
	$(CC_SHARED) $(CPPFLAGS_SHARED) $(INCLU_SHARED) -c -o $@ $<
else
	@echo "[Makefile]Error: libtype undefined " $(LIBTYPE)
endif


AM3_main_grbprotons.exe : $(OBJS) $(AM3_HEADERS) examples/AM3_main_grbprotons.o Makefile
	$(LD)  $(OBJS) examples/AM3_main_grbprotons.o -o bin/AM3_main_grbprotons.exe $(LDFLAGS) 

AM3_main.exe : $(OBJS) $(AM3_HEADERS) examples/AM3_main.o Makefile
	$(LD)  $(OBJS) examples/AM3_main.o -o bin/AM3_main.exe $(LDFLAGS) 

AM3_extfields.exe : $(OBJS) $(AM3_HEADERS) examples/AM3_extfields.o Makefile
	$(LD) $(OBJS) examples/AM3_extfields.o -o bin/AM3_extfields.exe $(LDFLAGS)

$(TARGET_LIB) : libpython/python_interface.o $(OBJS) $(AM3_HEADERS)
	@echo "Calling targetlib..."
	$(CC_SHARED) -o $@ $^ $(shell python3-config --libs) $(LDFLAGS_SHARED)

libpython/python_interface.o : libpython/python_interface.cc
	@echo "Compiling AM3 shared library with pybind..."
	$(CC_SHARED) $(CPPFLAGS_SHARED) $(INCLU_SHARED) -c $(PATH_TO_AM3)/libpython/python_interface.cc -o libpython/python_interface.o


.PHONY = all
all: lib main  main_grbprotons

# Removes all compiled files
.PHONY: clean
clean:
	rm -f $(OBJS) examples/AM3_main_grbprotons.o examples/AM3_extfields.o libpython/python_interface.o libpython/am3lib.so
