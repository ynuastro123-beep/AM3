# Welcome to the AM³ (Astrophysical Multi-Messenger Modeling) Software!

<p align="center">
  <img src="docs/media/logo.png" 
     width=30%
     height=auto 
     align="middle"/>
</p>


# Overview

AM³ is a software package for simulating lepto-hadronic interactions in astrophysical environments.
It solves the time-dependent partial differential equations for the energy spectra of electrons, positrons, protons, neutrons, photons, neutrinos as well as charged secondaries (pions and muons), immersed in an isotropic magnetic field. Crucially, it accounts for the fact that photons and charged secondaries emitted in electromagnetic and hadronic interactions feed back into the interaction rates in a time-dependent manner, therefore grasping non-linear effects including electromagnetic cascades. 

Among the state-of-the-art multi-messenger simulation tools [see Cerruti et al (2021)](https://doi.org/10.22323/1.395.0979) AM³ is the most computationally efficient, making it possible to scan vast source parameter scans and fit the observational data. It has been deployed to explain multi-wavelength observations from blazars, gamma-ray bursts and tidal disruption events, for a full list of references using AM³ see [below](#list-of-papers-based-on-am3).


In this open-source release, we are making AM³ available with all its current features. The solver consists of a C++ library that can be compiled and deployed directly. Alternatively, we provide Python users with an interface that allows you to compile a shared library exposing all of AM³'s high-level functions to Python 3. This means you can run simulations with AM³ in pure Python without any significant loss of efficiency.


# Documentation

A detailed user guide can be found under [this readthedocs](https://am3.readthedocs.io/en/latest/). 
Below we give (brief) instructions on installation and executions while referring to the readthedocs for a more detailed explanation and documentation of all available features.

# Citing AM³

If you use AM³ in you project, please cite Klinger et al. (2023) [arXiv e-print 2312.13371](https://arxiv.org/abs/2312.13371)


# Collaborating

Do you want to contribute to AM³? Great! You just need to create a DESY GitLab account. Go to [gitlab.desy.de](https://gitlab.desy.de/) and select 'sign in with Helmholtz AAI'. Most international science institutes should be on the list. Alternatively, you can register with your Google account (by selecting 'google' from the list).
Once your account is requested, send an email to [gitlab.service@desy.de](mailto:gitlab.service@desy.de) and ask to enable your account, specifying that you wish to contribute to AM³. If you have issues with this or have any other question, contact us at [contact-am3@desy.de](mailto:contact-am3@desy.de).


# Installation \& Execution: Manual Installation \& Execution through Python interface

This is a very short explanation how to compile and run AM³. A more detailed description can be found in [this readthedocs](https://am3.readthedocs.io/en/latest/).

## Prerequisites

- C++11 or above compiler & cmake (e.g. `sudo apt install g++ cmake` using apt)
- gsl library for mathematical special functions in C++ (e.g. `sudo apt install libgsl-dev libgsl` using apt)
- eigen3 library for matrix operations (e.g. `sudo apt install libeigen3-dev`)
- Python 3.x
- The dependencies to build the python project (`pybind11`, `scikit-build-core`) will be automatically installed by pip when installing AM³.

## Installing the Python package

am3 is using `scikit-build-core` to build a python package. If you just want to use am3 from Python, just run

```
$ pip install .
```
in the root of this repository.

After that, you should be able to
```
import am3
```

**3. Examples in python** 

The directory `examples/examples_in_python` contains Jupyter notebooks each containing a full AM³ workflow, from setting up the simulation to plotting the results.

## Building and Installing the C++ library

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


## Alternatives
- C++ : An example for a workflow in C++ can be found in `example/examples_in_cpp`.
- Using Docker/a GUI: See `GUI/README.md` for a detailed instruction. 

# Articles based on AM³ by the time of the first release:

## Blazars
 - [Gao et al., ApJ 843 (2017)](https://doi.org/10.3847/1538-4357/aa7754)
 - [Gao et al., Nature Astron. 3 (2019)](https://doi.org/10.1038/s41550-018-0610-1)
 - [Rodrigues et al., ApJ Lett. 874 (2019)](https://doi.org/10.3847/2041-8213/ab1267)
 - [Rodrigues et al., ApJ 912 (2021)](https://doi.org/10.3847/1538-4357/abe87b)
 - [Rodrigues et al., A&A 681 (2024) A119](https://arxiv.org/abs/2307.13024)

## Gamma-ray bursts
 - [Rudolph et al., ApJL 944 (2023)](https://doi.org/10.3847/2041-8213/acb6d7)
 - [Rudolph et al., ApJ 950 (2023)](https://doi.org/10.3847/1538-4357/acc861)
 - [Rudolph et al., ApJ.Lett. 961 (2024)](https://arxiv.org/abs/2309.08667)
 - [Klinger et al., arXiv 2403.13902 (2024)](https://arxiv.org/abs/2403.13902)

## Tidal disruption events
 - [Yuan et al., ApJ 956 (2023)](https://doi.org/10.3847/1538-4357/acf615)
 - [Yuan et al., arXiv: 2401.09320 (2024)](https://arxiv.org/abs/2401.09320)
 - [Yuan et al., arXiv: 2406.11513 (2024)](https://arxiv.org/abs/2406.11513)
