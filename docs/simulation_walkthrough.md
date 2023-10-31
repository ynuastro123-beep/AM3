# Running AM3

Here we provide a brief(!) overview of the different steps neccessary to set up and run a simulation in AM3. We recommend looking at the Quickstart and the Detailed example to gain more intuition on how to use AM3, explaining also how read-out and plotting work.

### Import the library

```python
import pybind_AM3 as am3
import numpy as np
```

### Initialize the data arrays and classes

```python
dat = am3.AM3Arrays()
rp = am3.RunParams()
ph = am3.PhysicsHandler(rp, dat)
sim= am3.SimulationManager(rp, ph)
io = am3.IO(sim, rp, dat)
```

### Set the source parameters

```python
c0 = 3.e10

Radius = 1.e15 # cm
Volume = 4/3*np.pi * Radius **3 # cm3
Emin_e = 1.e4 # eV
Emax_e = 1.e6 # eV
Pjet = 1.e44 # erg/s
Bfield = 0.1 # G


io.set_electron_powerlaw_injection_parameters(Volume, 
                                              Pjet,
                                              Emin_e,
                                              Emin_e,
                                              Emax_e,
                                              2.0,
                                              2.0,
                                              1.0)

io.set_solver_time_step(1e-3 * Radius / c0)
io.set_mag_field(Bfield)
io.set_escape_timescale(Radius/c0)

```

### Adjust the processes using switches 

```python
io.set_verbosity_level(0) # Less printing at each timestep

sim.process_electron_syn = 1 # electron synchrotron: ON
sim.process_electron_compton = 1 # electron inverse Compton: ON

sim.process_in = 1 # internal injection: ON
sim.internal_inj_type = 1 #internal injection type: 1= power-law

sim.process_annihilation = 0 # gamma-gamma annihilation: OFF

sim.process_escape = 1 # escape: ON

sim.process_adiabatic_cooling = 0 # adiabatic cooling: OFF
sim.process_expansion = 0 # volume expansion term: OFF

sim.process_parse_sed = 1

```

### Initialise Kernels and clear particles

```python
sim.InitKernels()
sim.Clear_Particles()
```

### Evolve one timestep

```python
sim.EvolveStep()
```
