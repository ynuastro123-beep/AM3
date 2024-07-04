(sec_run_with_c++)=
# Running from C++

Naturally written in C++, the code can also be run directly through C++ with a Makefile.
As the python binding is a direct mapping of functions, the functions/parameters in the main function are similar to the one in python (see python scripts). 

In contrast to simply importing AM$^3$ in Python with the command ```import am3```, when working with C++, it is necessary to include all AM$^3$ header files in the C++ manuscript and utilize a Makefile to specify the location of the AM$^3$ library. Typically, we employ a C++ script for executing AM$^3$ in order to test new features or modifications in the AM$^3$ source code. For users who do not intend to customize AM$^3$, we recommend utilizing the Python interface.

Nonetheless we here give a simple example.

One can run AM$^3$ with C++ by creating a C++ script, for example ```TestAM3withCpp.cc```, and a Makefile, e.g., ```Makefile_CPP```, in the AM$^3$ root directry. 

## C++ script example

In the C++ script, all AM$^3$ header file should be included. The class subjects should be declared according to C++ syntax. 

Here is one simple example
```cpp
#include "AM3/AM3Arrays.h"
#include "AM3/HadronicSynchrotron.h"
#include "AM3/PairProduction.h"    
#include "AM3/Acceleration.h"
#include "AM3/AM3.h"
#include "AM3/PhysicsHandler.h"
#include "AM3/Synchrotron.h"
#include "AM3/BetheHeitler.h"        
#include "AM3/Injection.h"
#include "AM3/PionDecay.h"
#include "AM3/consts.h"
#include "AM3/Escape.h"
#include "AM3/InverseCompton.h"
#include "AM3/RunParams.h"
#include "AM3/global_defs.h"
#include "AM3/Expansion.h"
#include "AM3/MuonDecay.h"
#include "AM3/SimulationManager.h"
#include "AM3/math.h"
#include "AM3/HadronicInverseCompton.h"
#include "AM3/PhotoPion.h"
#include "AM3/ProtonProton.h"
#include "AM3/Solver.h"
#include <iostream>

using namespace std;

int main()
{
    // refer to https://am3.readthedocs.io/en/latest/examples/blazar_detailed_example.html# for a detailed description of the functions

    AM3 am3;
    am3.set_estimate_max_energies(0);

    am3.set_process_parse_sed(1);
    am3.set_process_hadronic(1);
    am3.set_process_merge_positrons_into_electrons(0);
    am3.set_process_escape(1);
    am3.set_process_expansion(0);
    am3.set_process_adiabatic_cooling(1);
    am3.set_process_electron_syn(1);
    am3.set_process_ssa(1);
    am3.set_process_proton_syn(1);
    am3.set_process_quantum_syn(0);
    am3.set_process_electron_compton(1);
    am3.set_process_proton_compton(1);
    am3.set_process_compton_photon_energy_loss(0);
    am3.set_process_muon_syn(0);
    am3.set_process_pion_syn(0);
    am3.set_process_muon_compton(0);
    am3.set_process_pion_compton(0);
    
    am3.set_process_pion_decay(1);
    am3.set_process_muon_decay(1);
    
    am3.set_process_annihilation(1);
    am3.set_optimize_annihilation_pair_emission(1);
    
    am3.set_process_bethe_heitler(1);
    am3.set_optimize_bethe_heitler_outgoing_pairs_grid(1);
    am3.set_optimize_bethe_heitler_incoming_protons_min(1e12);
    am3.set_optimize_bethe_heitler_target_photon_max(1e6);
    
    am3.set_process_photopion(1);
    am3.set_optimize_photopion_target_photon_grid(1);
    am3.set_optimize_photopion_target_photon_max(1e6);
    
    am3.init_kernels();
    
    am3.set_mag_field(1.0);
    am3.set_escape_timescale(1e17 / 3e10);
    am3.set_solver_time_step(1e-1 * am3.get_escape_timescale());

    double volume = 4 * 3.14 / 3 * pow(1e17,3);
    
    double elec_emin =  1e8;
    double elec_emax =  1e11;
    double eindex =     2.02;
    double elum =       1.84e+41;

    double proton_emin =  1e10;
    double proton_emax =  1e17;
    double pindex =     1.0;
    double plum =       6.29e+43;

    cout<<"Set particle injections"<<endl;

    am3.clear_particle_densities();
    am3.set_powerlaw_injection_parameters_electrons(volume, elum, elec_emin, elec_emin, elec_emax, eindex, eindex, 1.0);
    am3.set_powerlaw_injection_parameters_protons(volume, plum, proton_emin, proton_emin, proton_emax, pindex, pindex, 1.0);
    double time = 0;
    am3.evolve_step();
    time += am3.get_solver_time_step();




    return 0;
}
```
## Makefile example

One Makefile, e.g., ```Makefile_CPP```, is needed to compile the C++ script with the AM$^3$ and link them to obtain the executable file ```TestAM3withCpp```. 

Here is an example

```make
PATH_TO_MAIN = .
PATH_TO_AM3 = .

CPP = c++

CPPFLAGS2 = -fPIC -O4 -std=c++11 -lgsl -lgslcblas
# The following for debugging mode:
#CPPFLAGS = -fopenmp -O0 -g -std=c++11 

# Linking flag for Eigen
PATH_TO_EIGEN = $(PATH_TO_AM3)/include/libEigen

# Linking flags for compiling shared library
INCLU = -I$(PATH_TO_AM3)/include -I$(PATH_TO_EIGEN) 

# AM3 modules
AM3_SRCS = $(wildcard $(PATH_TO_AM3)/src/*.cc)
AM3_OBJS = $(AM3_SRCS:.cc=.o)
AM3_HEADERS = $(wildcard $(PATH_TO_AM3)/include/AM3/*.h)

$(PATH_TO_AM3)/src/%.o : $(PATH_TO_AM3)/src/%.cc
	@echo "Compiling AM3 library..."
	$(CPP) $(CPPFLAGS2)  $(INCLU) -c -o $@ $<

all : $(PATH_TO_MAIN)/TestAM3withCpp

$(PATH_TO_MAIN)/TestAM3withCpp :  $(PATH_TO_MAIN)/TestAM3withCpp.o $(AM3_OBJS) 
	$(CPP) $(PATH_TO_MAIN)/TestAM3withCpp.o $(AM3_OBJS) -o $(PATH_TO_MAIN)/TestAM3withCpp $(CPPFLAGS2)

$(PATH_TO_MAIN)/TestAM3withCpp.o : $(PATH_TO_MAIN)/TestAM3withCpp.cc
	$(CPP) $(CPPFLAGS2)  $(INCLU) -c $(PATH_TO_MAIN)/TestAM3withCpp.cc -o $(PATH_TO_MAIN)/TestAM3withCpp.o

.PHONY: clean
clean:
	rm -f $(PATH_TO_MAIN)/TestAM3withCpp.o $(AM3_OBJS) 

```

## Running the code

With ```TestAM3withCpp``` and ```TestAM3withCpp.cc``` in the AM$^3$ root directory, one can compile and run the C++ code with the shell command
```
$ make -f Makefile_CPP && ./TestAM3withCpp
```
The object files can be removed by running
```
$ make clean -f Makefile_CPP
```
