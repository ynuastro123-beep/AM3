(code_overview)=
# Overview of AM3

AM3 calculates the time-dependent evolution of the following particle species, assumed to be immersed in a homogeneous and isotropic region and magnetic field:

|Particle                  | Designation in Python methods   |Internal C++ designation|
| -------------            | ---------                       | -----------            |
$\gamma$                   | `photons`                    |  LepG          |
$\text{e}^+$ and $\text{e}^-$ | `pairs`               |                |
$\text{e}^-$             | `electrons`                  |  LepE          |
$\text{e}^+$             | `positrons`                  |  LepP          |
$\text{p}$               | `protons`                    |  HadP          |
$\text{n}$               | `neutrons`                   |  HadN          |
$\pi$ (both signs)         | `pions`                      |                |
$\pi^+$                    | `pi_plus`                    |  Pip           |
$\pi^-$                    | `pi_minus`                   |  Pim           |
$\mu$ (both signs and handedness)| `muons`                |                |
$\mu^-_\text{L}$         | `mu_minus_left`              |  MmL           |
$\mu^-_\text{R}$         | `mu_minus_right`             |  MmR           |
$\mu^+_\text{L}$         | `mu_plus_left`               |  MpL           |
$\mu^+_\text{R}$         | `mu_plus_right`              |  MpR           |
$\nu$ (all flavors)        | `neutrinos`                  |                |
$\nu_{\mu}$                | `muon_neutrinos`             |  Num           |
$\bar{\nu}_\mu$            | `muon_anti_neutrinos`        |  NumA          |
$\nu_\text{e}$           | `electron_neutrinos`         |  Nue           |
$\bar{\nu}_\text{e}$     | `electron_anti_neutrinos`    |  NueA          |

The evolution of particle number density spectra $n$ as a function of time $t$ is calculated numerically by solving a system of time-dependent partial differential equations of the form

$$\partial_{t} n(E,t)=-\partial_{E} \dot{E}(E,t)n(E,t)-\alpha(E,t) n(E,t)+Q(E,t) \, .$$

This includes terms representing cooling [ $\dot{E}(E,t)$ ], escape/sink [ $\alpha(E,t)$ ] and injection/source [ $Q(E,t)$ ]. Specifically, the following physics processes are taken into account: 


|Process                        |Designation in Python methods   | Terms entering the differential equations               |
|--------                       | ------------     | ------------------------------                                        |   
|Synchrotron                    | `syn`            | $Q_\gamma$, $\alpha_\gamma$, $\dot{E}$ for all charged particles      |
|Inverse Compton                | `compton`        | $Q_\gamma$, $\alpha_\gamma$, $\dot{E}$ for all charged particles      |
|$\gamma \gamma$ annihilation   | `annnihilation`  | $\alpha_\gamma$, $Q_{e^{\pm}}$                                        |
|Photo-pair production          | `bethe_heitler`  | $\dot{E}_p$, $Q_{e^{\pm}}$                                            |
|Photo-pion production          | `photopion`      | $\alpha_{\gamma}$, $\alpha_p$, $Q_{\pi^\pm}$, $Q_\gamma$              |
|Proton-proton interactions     | `pp`             | $\alpha_p$, $Q_{\pi^\pm}$, $Q_\gamma$                                 |
|Expansion of the regino.       | `expansion`      | $\alpha$ for all particles                                            |
|Adiabatic cooling              | `adiabatic`      | $\dot{E}$ for all charged particles                                   |
|Escape                         | `escape`         | $\alpha$ for all particles                                            |
|Pion decay                     | `pion_decay`     | $\alpha_{\pi^\pm}$, $Q_{\mu^\pm}$, $Q_{\nu_\mu}$                      |
|Muon decay                     | `muon_decay`     | $\alpha_{\mu^\pm}$, $Q_{e^{\pm}}$, $Q_{\nu_\mu}$, $Q_{\nu_e}$           |
|Injection                      | `injection`      | $Q_{e^{-}}$, $Q_{p}$                                                  |

**Notes**: (1) Due to their short lifetime, neutral pions are assumed to decay instantaneously. For photo-pion production we hence don't list a source term for neutral pions but instead a photon source term. (2) Injection here refers to the build-in injection. Arbitrary injection is possible by passing arrays. 

For details on the implementation of the different processes we point to [Gao et al - new paper placeholder]. The flexibility of AM3 is implemented by *switches* which allow to turn on/off processes and sub-processes. We provide a comprehensive list [here](sec_list_of_switches).


## Basic code structure

Internally, each physics process is implemented in a separate C++ module, contained in .cc files such as `BetheHeitler.cc`. The solver methods are stored in `Solver.cc`, including lepton, muon and pion inverse Compton and synchrotron radiation.

Because the Python interface allows the user to fully interact with the code features needed for performing siulations, the internal C++ structure is mostly relevant at the developer level. The C++ structure underlying each Python method can be traced back by consulting the Python interface file, under `libpython/python_interface.cc`. 

In the following, we assume that AM3 has been compiled using `make clean; make lib` and imported as a Python module using `import am3`. 

The AM3 Python interface communicates with five classes of the underlying C++ structure:

- `RunParams` holds the simulation parameters, such as the source details. Initialize this object using `rp = am3.RunParams()`;

- `AM3Arrays` holds the arrays containing the particle number densities, interaction rates and injection rates during the simulation. Only initialization is required using `dat = am3.AM3Arrays()`. All values can be accessed through the I/O class;

-  `SimulationManager` is the core class managing the simulation. Initialize this object using `sim = am3.SimulationManager(rp, ph)`;

- `PhysicsHandler` is a helper class to collect all physics processes. After creating a `RunParams` object and a `AM3Arrays` object, initialize this object with `ph = am3.PhysicsHandler(rp, dat)`;

- `IO` contains the input/output functions to set and access simulation parameters, injection rates and current particle densities, and to access energy grids and current interaction rates.  After creating objects of the above classes, initialize an I/O object by using `io = am3.IO(sim, rp, dat)`.


## Energy Grids

AM3 works with four different energy grids, all equally spaced in logarithmic space (natural base $e$). These grids are specified at the pre-compiler level and therefore cannot be changed once the AM3 shared library is compiled.

- **Photon grid.** Access in eV with `io.get_egrid_photons()`.\
  Default: 620 bins, from 85 MHz up to 270 EeV.

-  **"Leptonic" grid (electrons and positrons).** Access values in eV with `io.get_egrid_lep()`.\
  Default: 340 bins, from $m_e c^2$ up to 270 EeV.

- **"Hadronic" grid (protons, neutrons, pions, and muons).** Access  values in eV with `io.get_egrid_had()`.\
  Default: 314 bins, from $m_p c^2$ up to 40 ZeV or 40,000 EeV.

-  **"Neutrino" grid.** Access values in eV with `io.get_egrid_neutrinos()`.\
  Default: 464 bins, from 300 eV up to 39 ZeV.

### Optimizing the energy grids in the C++ source code

To optimize performance or memory consumption, the default energy grids can be shortened. Since they are defined at the precompiler level, this change must be performed in the C++ source code and the library then re-compiled from scratch using `make clean; make lib`. 

The sizes of the energy grids are given by parameters defined in `include/AM3/global_defs.h`, as follows:

- Photon grid: `electron_mass * c**2 * exp((XI + i) * D_X)`, with `0 <= i < NBINS_PHO`.\
  The `XI` parameter, which is a negative integer, determines the origin of the photon grid compared to the origin of the electron grid, which is fixed to $m_e$;

- "Leptonic" grid: `electron_mass * c**2 * exp(i * D_X)`, with `0 <= i < NBINS_PHO + XI`.

- "Hadronic" grid:  `proton_mass * c**2 * exp(i * D_X)`, with `0 <= i < NBINS_PHO + XI - 26`;

-  Neutrino grid: `(306 eV) * exp(i * D_X)`, with `0 <= i < NBINS_PHO + XI +124`.

By manually changing the default values of `NINS_PHO`=620 and `XI`=-280 and then re-compiling the AM3 library, all particle energy grids will be adjusted according to the above relations.

The logarithmic grid spacing, `D_X=0.1`, corresponds to a factor of `exp(0.1)=1.1` between consecutive energy bins for all particle species. This value should **not** be changed.

## Simulation Parameters

|  Escape timescale, `rp.escape_timescale`<br />*This will typically represent the light-crossing time of the region, and it affects the physical escape of the particles (see escape fractions below)*.|
|----------------------|
| Access current value in seconds with `io.get_escape_timescale()`.|
| It should be set before the beginning of the simulation with `io.set_escape_timescale(t_in_seconds)`. It may also be changed at any point during runtime. |

**Note:** physical escape is only included in the solver when the corresponding switch is turned on *(see section on process switches below)*. If that switch is off, the escape timescale and escape fractions will not play a role in the simulation. 

| Escape fraction `rp.escape_fraction_<particle>`<br />*Here, `<particle>` can be `photons`, `electrons`, `protons`, `neutrons`, `pions`, `muons`, or `neutrinos`.* |
|----------------------|
| The absolute rate of physical escape of each particle species is given in $s^{-1}$ by `1/(rp.escape_timescale * rp.escape_fraction_<particle>)`.|
| Access current value in seconds with `io.get_escape_timescale()`. The default value is 1.0 for all species, which represents a purely advective escape scenario, for example through relativistc winds.|
| This may be adjusted before the beginning of the simulation with `io.set_escape_fraction_<particle>(fraction)`. It may also be changed at any point during runtime.|
|The functions `io.set_escape_fraction_charged_particles(fraction)`and `io.set_escape_fraction_neutral_particles(fraction)` can also be used to set the same escape fraction for all charged and neutral particles, respectively. Setting an escape fraction smaller than unity for charged particles can help emulate magnetic field confinement. Note, however, that the current distribution only includes energy-independent escape fractions.|

| Expansion timescale, `rp.expansion_timescale` <br />*Physical expansion of the simulated region*|
|----------------------|
| Access current value in seconds with `io.get_expansion_timescale()`.|
| It should be set before the beginning of the simulation with `io.set_expansion_timescale(t_in_seconds)`. It may also be changed at any point during runtime.|
  
**Note 1:** The expansion timescale affects (a) the expansion of the volume of the simulated region with time, which leads to a gradual dilution of the particle densities of all species; and (b) energy losses by charged particles due to adiabatic cooling, due to their electromagnetic coupling to the expanding plasma.

**Note 2:** volume expansion and adiabatic cooling of charged particles are only included in the solver when the respective switches are turned on *(see section on process switches below)*. If both switches are off, the expansion timescale will not play a role in the simulation. 

| Magnetic field strength, `rp.mag_field` <br />*The magnetic field is considered homogeneous and isotropic.*|
|----------------------|
| Access current value in gauss using `io.get_mag_field()`|
| It should be set before the beginning of the simulation with `io.set_mag_field(b_in_gauss)`. It may also be changed at any point during runtime with the same set function. Every time this function is called, the kernels that depend on the magnetic field are automatically re-calculated with the updated magnetic field value.|

| Density of target protons, `rp.pp_target_proton_density` <br />*Density of target protons for pp interactions, assumed to be homogeneously distributed*|
|----------------------|
| Access current value in protons per cubic centimeter using `io.get_pp_target_proton_density()` (default: 0.0)|
| If accounting for proton-proton interactions, this parameter should be set before the beginning of the simulation with `io.set_pp_target_proton_density(protons_per_cm3)`. It may also be changed at any point during runtime with the same set function.|

**Note:** This parameter is only relevant when pp interactions are turned on (`sim.process_pp=1`, see switch section below).

| Time step of the numerical solver, `rp.dt` <br />*This controls the precision of the solver in the time domain.*|
|----------------------|
| Access current value in seconds with `io.get_solver_time_step()`.|
| The default value is a conservative `1e-3 * rp.escape_timescale`.|
| This value may be adjusted before the beginning of the simulation  via `io.set_solver_time_step(step_in_seconds)`. It may also be changed at any point during runtime.|

**Note:** For a typical AGN simulation (see external field notebook under `examples`), this may typically be increased for the sake of performance. On the contrary, for very extreme environments with high optical thickness, the time step may have to be reduced to avoid imprecisions derived from hardness problems (see *Word of caution* section below)

|`rp.PrintParams()` prints a summary of the current parameter values.|
|------------|

## Accessing the current particle density spectra

The current particle density spectra can be accessed in the form of Numpy arrays in units of $\text{cm}^{-3}$, using

```
io.get_<particle>()
```

where `<particle>` represents one of the Python particle designations provided at the beginning of this overview. For example, `io.get_photons()` returns the current photon density spectrum per cubic  centimeter. Before the first step of the time-dependent solver is performed, all particle densities are initialized to zero.

The particle densities can also be set at any moment during runtime using

```
io.set_<particle>(array_particles_per_cm3)
```

Note, however, that this does not simulate particle injection, since it does not implement any source term in the equations. Instead, it sipmply re-defines the density spectrum of a given particle species at the current time and it overwrites any spectrum self-consistently emitted until that point. For particle injection methods, see below. 

#### Accessing particle emission from a specific process

It is possible to access the current density spectrum of electron-positron pairs produced by specific processes by using

```
io.get_pairs_<process>() # array with particles per cubic centimeter
```

where `<process>` can be `injected`, `annihilation`, `bethe_heitler`, or `photopion`.

Additionally, by switching on `sim.process_parse_sed=1` before the beginning of the simulation, the photons emitted by the different processes are also accounted for separately, and their density spectra can be accessed with the following command syntax:

| Command | `<particle>` options   | `<process>` options | 
|---------|---------------------|---------------------|
| `io.get_photons_<particle>_<process>()` | `injected_electrons`, <br />`annihilation_pairs`, <br />`bethe_heitler_pairs`, <br />`photo_meson_pairs`, <br />`pions`, <br />`muons` | `syn` (synchrotron), <br />`compton` (inverse Compton), <br />`syn_compton` (sum of both) |
|`io.get_photons_pi0_decay()` |      -   | -     | 

For example, by calling

```
io.get_photons_photo_meson_pairs_compton() # array in photons per cubic centimeter 
```

we retrieve an array with the density spectrum of inverse Compton radiation emitted by electron/positron pairs produced via the photo-meson process.


## Accessing interaction timescales

Interaction timescales can be accessed with the following syntax:

```
io.get_t_<particle>_<process>() # array with timescales in seconds
```

The possible `<particle>` and `<process>` terms are listed below.

| `<particle>` options | `<process>` options | Definition |
|----------------------|---------------------|------------|
| `photon`             | `ssa`               | Attenuation due to synchrotron self\-absorption |
|                      | `compton`           | Upscattering due to inverse Compton |
|                      | `escape`            | Physical escape |
|                      | `annihilation`      | Annihilation into pairs |
|                      | `emission_from_syn` | Total synchrotron emission timescale |
|                      | `emission_from_ic`  | Total inverse Compton emission timescale |
|                      | `emission_from_pi0` | Total emission timescale from neutral pion decay |
|                      | `photopion`         | Total emission timescale from photopion secondaries |
||||
| `electron` | `syn` | Synchrotron interaction timescale |
|            | `compton` | Inverse Compton interaction timescale |
|            | `escape` | Sink timescale due to phsyical escape |
|            | `emission_from_annihilation` | Pair emission from photon\-photon annihilation |
|            | `emission_from_bethe_heitler` | Pair emission from Bethe\-Heitler |
|            | `emission_from_muon_decay` | Electron and positron emission from muon decay | 
|            | `acceleration` | Acceleration timescale (see below) |
||||
| `proton`  | `syn` | Synchrotron interaction timescale |
|           | `compton` | Inverse Compton interaction timescale |
|           | `escape` | Sink timescale due to phsyical escape |
|           | `bethe_heitler` | Proton Bethe\-Heitler interaction |
|           | `photopion` | Proton photopion interaction | 
|           | `pp` | Proton\-proton interactions |
|           | `acceleration` | Acceleration timescale (see below) | 
||||
| `pion`    | `syn` | Synchrotron interaction timescale
| `muon`    | `compton` | Inverse Compton interaction timescale
|           | `escape` | Sink timescale due to phsyical escape |
|           | `decay` | Sink timescale due to decay |

As we can see, in addition to the processes that can be explicitly simulated, is is possible to retrieve the acceleration timescale for electrons and protons for purposes of plotting and comparing. It is defined as 

$$t^{-1}_{\text{acc}} (E) = \frac{\eta e c B}{E}$$

for a particle of energy $E$ and electric charge $e$ in a magnetic field $B$. The acceleration efficiency $\eta$ can be set through `rp.eta_Bohm_Lep` (for leptons) and `rp.eta_Bohm_Had` (for hadrons). From this, code-internally also the maximum energy can be determined, balancing losses and acceleration, using `sim.Estimate_MaximumLeptonEnergy()` and `sim.Estimate_MaximumProtonEnergy()`.

## Particle injection

To inject a given particle distribution, use the respective "set injection" methods of the I/O module:

```
io.set_injection_rate_<particle>(array_in_particle_number_per_second_per_cm3)
```

where `<particle>` represents one of the names provided at the beginning of this overview. Generic names like `pairs`, `muons`, and `pions` are not available here, since the specific species must be specified (e.g. `io.set_injection_rate_pi0`). The array size must correspond to the size of the energy grid of the respective species.

The current injection rates can be accessed through

```
io.get_injection_rate_<particle>()
```

which returns an array containing the number of particles injected per cubic centimeter per second. This does not include injection due to particle interactions, but refers only to the injection rates set by the user.

In gerenal, this represents external injection of particles. In the case of electrons and protons, it emulates pre-acceleration, while in the case of photons, it emulates an eternal photon field, such as from a broad line region surrounding an AGN jet (see `examples/exaples_in_python/example_blazar_external_field.ipynb`). 

Injection rate arrays are initialized to zeros, and can be set prior to the beginning of the time-dependent simulation or at any point during the simulation. Once an injection spectrum is defined using the above method, an injection term is aded to the equations. Particles of that species will be injected into the system at the given rates at every time stap until the end of the simulation, or until the same method is called again with a different input. 

### Injection of protons and electrons using template power-law spectra

Additionally to the above-mentioned injeciton methods, cosmic-ray electrons and protons can also be injected in the form of a power-law spectrum by means of template functions:

```
io.set_powerlaw_injection_parameters_electrons(volume_in_cm3, 
                                               injection_luminosity_in_erg_per_s,
                                               emin_in_eV, 
                                               ebreak_in_eV,
                                               emax_in_eV,
                                               index_below_break, 
                                               index_above_break,
                                               cutoff_steepness)
```

and similarly for protons. For example, to inject a simple $E^{-2}$ power-law proton spectrum ranging from cold protons up to 1 PeV with a simple exponential cutoff, we would use

```
light_speed = 3e10 # cm/s
volume = 4/3. * np.pi * (io.get_escape_timescale * light_speed) ** 3 # cm
io.set_powerlaw_injection_parameters_electrons(volume, # cm
                                               1e45,   # erg/s
                                               1e9,    # eV
                                               1e9,    # eV
                                               1e15,   # eV
                                               2.0,  
                                               2.0,
                                               1.0     # cutoff steepness
                                               )

```

This method can be called at any time during the simulation. It overwrites any injection of the same particle species set previously either using this method or `io.set_injection_rate_<particle>()`.

## Word of caution

- **Radiation energy density.**: In principle, it is possible to reach a regime of catastrophically high radiation densities where the solver actually crashes due to numerical instability. The typical signature of this unstable regime is an exponential photon buildup followed by the replacement of densities and interaction rates with `nan`s. This may be triggered by high injection luminosities of cosmic-ray electrons, cosmic-ray protons, or external photons, coupled with a strong magnetic field, or a low escape rate that leads to unphysical particle pileup over time. **AM3 has no inbuilt sanity check for the selected simulation parameters, the injected particle rates, or the current radiation density levels. It is up to the user to verify at the end of the simulation that the densities and interaction rates are finite so as to confirm the validity of the predicted emission.**

<br>

- **Solver time step.**: As discussed under *Simulation Parameters*, the timestep of the numerical solver can be adjusted by the user for efficiency purposes. For example, in the AGN simulaton provided under `examples/examples_in_python`, the system is optically thin and a timestep of 10% of the dynamical timescale was sufficient to capture even the fastest high-energy interactions. The numerical solver may not capture the process correctly if the time step selected is several orders of magnitude larger than the interaction timescales. Therefore, when simulating very optically thick environments, an adequately small time step has to be adopted by the user. **AM3 does not internally check the relationship between the selected solver time step and the interaction timescales, nor the potential innaccuracies that can arise from setting time steps that are too large. It is up to the user to test the accuracy of the results, for example by checking that the predicted emission spectrum remains the same when a smaller solver time step is selected.**

<br>

- **Flexibility of the model.** One of the useful features of this release of AM3 is its generality regarding the geometry and nature of the environment being simulated. This empowers the user to build their own astrophysical model in a modular fashion; and with this great power comes also great responsibility. Users are free to apply AM3 to sources and environments that go beyond those tested so far, but they should be mindful of the underlying physics and critically evaluate the results produced. The AM3 team disclaims any responsibility for unintended or unphysical outcomes, including those resulting from oversights, errors, or misinterpretation in the application of the code. **The user is solely responsible for comprehensively testing and validating the code when applying it to their specific purpose.**
