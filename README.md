# [THIS REPOSITORY IS STILL UNDER CONSTRUCTION. STAY TUNED!]

# Welcome to the AM3 (Astrophysical Multi-Messenger Modeling) Software!

<p align="center">
  <img src="docs/media/logo.png" 
     width=30%
     height=auto 
     align="middle"/>
</p>

  
  

# Overview

AM3 is a software package for simulating lepto-hadronic interactions in astrophysical environments.
It solves the time-dependent partial differential equations for the energy spectra of electrons, positrons, protons, neutrons, photons, neutrinos as well as charged secondaries (pions and muons), immersed in an isotropic magnetic field. Crucially, it accounts for the fact that photons and charged secondaries emitted in electromagnetic and hadronic interactions feed back into the interaction rates in a time-dependent manner, therefore grasping non-linear effects including electromagnetic cascades. 

Among the state-of-the-art multi-messenger simulation tools [see Cerruti et al (2021)](https://doi.org/10.22323/1.395.0979) AM3 is the most computationally efficient, making it possible to scan vast source parameter scans and fit the observational data. It has been deployed to explain multi-wavelength observations from blazars, gamma-ray bursts and tidal disruption events, for a full list of references using AM3 see [below](#list-of-papers-based-on-am3).


In this open-source release, we are making AM3 available with all its current features. The solver consists of a C++ library that can be compiled and deployed directly. Alternatively, we provide Python users with an interface that allows you to compile a shared library exposing all of AM3's high-level functions to Python 3. This means you can run simulations with AM3 in pure Python without any significant loss of efficiency.

# Documentation, Referencing and Collaborating

A detailed user guide can be found under [this readthedocs](https://am3.readthedocs.io/en/latest/). 
Below we give (brief) instructions on installation and executions while referring to the readthedocs for a more detailed explanation and documentation of all available features.

If you use AM3 for you project, please cite 
Klinger at el (in preparation)

You want to contribute to AM3? Great! You will need to register for a DESY gitlab account. For this, go to [gitlab.desy.de](https://gitlab.desy.de/) and select 'sign in with Helmholtz AAI'. Most (international) universities/science centers should be in the list, alternatively you can also register with your google account (by selecting 'google' from the list).
Once your account is requested, send an email to [gitlab.service@desy.de](mailto:gitlab.service@desy.de), asking to enable your account (potentially specifying that you wish to contribute to AM3). If you have issues with this, contact us through [contact-am3@desy.de](mailto:contact-am3@desy.de).

# Prerequisites

1. If using Docker:
    - Docker
    - Python 3.x
    - Pip

2. If compiling and running from Python: 
    - C++11 or aove compiler & make (e.g. `sudo apt install make` and  `sudo apt install gcc-c++` using apt)
    - gsl library for mathematical special functions in C++ (e.g. `sudo apt install libgsl-dev libgsl` using apt)
    - eigen library for matrix operations (currently included in the repo)
    - Python 3.x
    - pybind11 (e.g. `conda install pybind11` using conda)
    - numpy (e.g. `conda install numpy` using numpy)

Running directly in AM3s native language C++ is also possible, removing the requirements of \[Python 3.x, pybind11, numpy \] from the above list.



# Installation \& Execution

## Using Docker

You can install the code via Docker using different files based on your OS:

* Linux

```bash
$ sudo ./linux/install_linux.sh
```

* Mac (Intel)

```bash
$ sudo ./max_intel/install_mac.sh
```

* Mac (AMR - M1 / M2)

```bash
$ sudo ./mac_M1/install_mac_M1.sh
```

Make sure to use sudo and give rights to use these executables.


### Running the code

To run the code, pass the necessary arguments to the installation commands. For example on Linux:

```bash
$ ./linux/install_linux.sh {"rblob":1.0+17,"magfield":0.05,"egammamin":1e+2,"egammabrk":1e+5,"egammamax":1e+5,"eindex":2.0"eindex_brk":3.0,"elum":1e+42,"lorentz":25,"z":0.01}
```

Replace the values in the JSON object with the desired parameters.

### Running the GUI

Warning : the GUI has only been tested on Linux. 

To run the GUI code, install the required libraries via pip :

```bash
$ pip install requirements_GUI.txt
```

Then, with sudo and giving full rights :

```bash
python3 GUI_AM3.py
```

## Manual Installation \& Execution

### Python interface 

**1. Making AM3** 

Simply use `make` in the root AM3 directory to compile and link AM3 for the first time using the Makefile provided. For remaking remember to `make clean` first. 

Running `make lib` compiles the core C++ library followed by the shared Python library. 
If successful, this should appear as `$PYTHON_ROOT/lib/pybind_am3.so`, where `$PYTHON_ROOT` is the root directory of this repository.

To build AM3 Python library on MacOS, use the local python3 (e.g., from `/usr/local/bin/python3`) instead of the conda/anaconda one to avoid pybind11 issues.

**2. Import the library to python**
It is important to add the absolute path of the `lib/` subdirectory to your `PYTHONPATH`.

You can then import it as a module in the beginning if your Python routine:

```
import pybind_am3 as am3
```

**3. Examples in python** 

The directory `examples/examples_in_python` contains Jupyter notebooks each containing a full AM3 workflow, from setting up the simulation to plotting the results.


### In C++

An example for a workflow in C++ can be found in `examples/examples_in_cpp`.

# (Inextensive) list of papers based on AM3
 - [Gao et al, ApJ 843 (2017)](https://doi.org/10.3847/1538-4357/aa7754)
 - [Gao et al, Nature Astron. 3 (2019)](https://doi.org/10.1038/s41550-018-0610-1)
 - [Rodrigues et al, ApJ Lett. 874 (2019)](https://doi.org/10.3847/2041-8213/ab1267)
 - [Rodrigues et al, ApJ 912 (2021)](https://doi.org/10.3847/1538-4357/abe87b)
 - [Rudolph et al, ApJL 944 (2023)](https://doi.org/10.3847/2041-8213/acb6d7)
 - [Rudolph et al, ApJ 950 (2023)](https://doi.org/10.3847/1538-4357/acc861)
 - [Yuan et al, ApJ 956 (2023)](https://doi.org/10.3847/1538-4357/acf615)
 - [Rudolph et al, arXiv 2309.08667 (2023)](https://arxiv.org/abs/2309.08667)
