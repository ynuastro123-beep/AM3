# Running AM3

Here we provide a brief(!) overview of the different steps neccessary to set up and run a simulation in AM3, using a simple leptonic case. We recommend looking at the Quickstart and the Detailed example to gain more intuition on how to use AM3, explaining also how read-out and plotting work.

### Import the library

```python
import sys
sys.path.append("../../libpython/") # adjust this to point to your compiled library. 
import am3lib as am3lib
import numpy as np
```

### Initialize am3

```python
am3 = am3lib.AM3()
```


### Set the energy address

Set photon energy grid to $10^{-6} -- 10^{22}$ eV ($10^3$ is the minimum of the neutrino grid, irrelevant for a leptonic scenario).

```python
am3.update_energy_grid(1e-6, 1e3, 1e22)
```


### Set the source parameters

Specifying the Radius of a spherical radiation zone, the injection power (in the comoving frame) and magnetic field. 

```python
c0 = 3.e10

Radius = 1.e15 # cm
Volume = 4/3*np.pi * Radius **3 # cm3
Pjet = 1.e44 # erg/s
Bfield = 0.1 # G


am3.set_mag_field(Bfield)
am3.set_escape_timescale(Radius/c0)
am3.set_solver_time_step(1e-2 * Radius/c0)

```

### Set injection

Inject a simple single power law distribution of electrons.

```python
am3.set_powerlaw_injection_parameters_electrons(
    Volume, 
    Pjet,
    2. * m_e_GeV * 1e9, # power-law minimum Lorentz factor of electrons: 2
    2. * m_e_GeV * 1e9, # repeat minimum Lorentz factor to make broken power law a single power law
    1.e3 * m_e_GeV * 1e9, # power-law minimum Lorentz factor of electrons: 1000
    2.0, # power law index of electrons
    2.0, # repeat power law index of electrons to make broken power law a single power law
    1.0) # simple exponential cutoff
```

### Adjust the processes using switches 

```python
# excape
am3.set_process_escape(1)

# expansion related
am3.set_process_adiabatic_cooling(0)
am3.set_process_expansion(0)

# synchrotron
am3.set_process_electron_syn(1)
am3.set_process_ssa(1)

# inverse Compton
am3.set_process_electron_compton(1)

# pair production (gamma+gamma -> e- + e+)
am3.set_process_annihilation(1)


# parse SED by components
am3.set_process_parse_sed(1)

```

### Initialise Kernels and clear particle arrays

The Kernels are pre-computed for each run, accounting for the specified processes and grids.

```python
am3.init_kernels()
am3.clear_particle_densities()
```

### Evolve one timestep

Now evolve the system by the time-step defined above (in s). 
```python
am3.evolve_step()
```
