# Installation

Download the [latest release](https://gitlab.desy.de/am3/am3), or clone the repository with `git clone https://gitlab.desy.de/am3/am3.git`

AM$^3$ can be installed either through docker or by compiling the code yourself. 
Here we describe how to run compile the code yourself and import it into python,
see [this page](sec_run_with_docker) for running using docker or [this page](sec_run_with_c++)  for running directly in C++.

Due to library dependencies we stronlgy recommend compiling and using in the same environment! 
This implies *(a)* compiling on the machine (or laptop) that you want to use it on, ideally *(b)* also in the same python environment. 
The latter can be realised by creating a fixed conda environment in which you first compile and later also run the code. 

## Prerequisites

External dependencies for both Python and C++ builds:

- Eigen3 library: install through your standard package manager (apt/dnf/...) e.g. using apt: `sudo apt install libeigen3-dev`
- gsl library: install through your standard package manager (apt/dnf/...) e.g. using apt: `sudo apt install libgsl-dev libgsl`
- C++ compiler: install through your standard package manager (apt/dnf/...) e.g. using apt: `sudo apt install g++`

For the Python build: python 3.7+

For the C++ build:
- cmake: install through your standard package manager (apt/dnf/...) e.g. using apt: `sudo apt install cmake`



## Installing the python bindings

Just run `pip install .`.

You may want to create a new virtual environment for am3 first, e.g.:

```
$ python -m venv venv
$ source venv/bin/activate
$ pip intall venv
```

You can also install am3 in "development mode", this will rebuild the C++ code on import automatically,
so you can even change the C++ code and immediately see the effect of changes:

```
$ python3 -m venv venv
$ source venv/bin/activate
$ pip install 'scikit-build-core[pyproject]' pybind11 ninja cmake'
$ pip install -e '.[all]' --no-build-isolation --config-settings=editable.rebuild=true --config-settings=build-dir=build
```


## Installing AM3 as a C++ library

The C++ library is using cmake as a build system, to configure, build and install AM³:

```
$ cmake -S . -B build
$ cmake --build build
$ cmake --install build
```

### Common cmake configuration options

All these options need to be passed to the first `cmake` call above (`cmake -S . -B build`).

* To install `am3` into a custom location, as you might not have access to `/usr/bin`, add
    ```
    -DCMAKE_INSTALL_PREFIX=~/.local/am3
    ```

* If you just want to build the C++ library, and not the python bindings:
    ```
    -DPYTHON=OFF
    ```

### Using AM3 C++ library

See `examples/examples_in_cpp/cmake` for a minimum example,
it boils down to:
```
find_package(AM3 CONFIG REQUIRED)
target_link_libraries(your_program PRIVATE AM3::am3)
```
