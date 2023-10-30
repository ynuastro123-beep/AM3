(sec_list_of_switches)=
# List of switches

$$\partial_{t} n(E,t)=-\partial_{E} \dot{E}(E,t)n(E,t)-\alpha(E,t) n(E,t)+Q(E,t)$$.



The flexibility of AM3 is implemented by *switches* which allow to turn on/off processes in much detail.


Interaction channels can be switched on and off individually by means of binary switches. For example, setting 

```
sim.process_electron_compton_cooling = 1
```

switches on electron and positron energy losses due to inverse Compton scattering. On the contrary, setting a process to `0` makes the solver skip the calculation of that process. This can be used for testing purposes, or to improve the code performance in cases where it is known that a given process is not relevant.
We here collect the main switches, a further detailed list can be found [on this page](sec_list_of_switches).

#### Switches for energy loss and secondary emission

|Process | Switch                              | Value | Default |
|----------------------------------|------------|---------------|----|
| Synchrotron| `sim.process_<particle>_syn`                     |`0` (off) / `1` (on) | `1` for `electron` and `proton`,<br />`0` for `pion` and `muon` |
| Inverse Compton| `sim.process_<particle>_compton`             |`0` (off) / `1` (on) | `1` for `electron` and `proton`,<br /> `0` for `pion` and `muon` |
| Photon-photon pair production | `sim.process_annihilation`    |`0` (off) / `1` (on) | `1` | 
| Bethe-Heitler pair production | `sim.process_bethe_heitler`   |`0` (off) / `1` (on) | `1` |   
| Photopion production | `sim.process_photopion`   | `0` (off)/`1` (on)   |`1` |                         
| Proton-proton interactions | `sim.process_pp`  |`0` (off) / `1` (on) | `1` |

For every master switch listed above, there is an additional `_cooling` switch for energy losses and a `_emission` switch for photon emission.

For example, by setting

```
sim.process_muon_syn_cooling = 1
sim.process_muon_syn_cooling_cooling = 1
sim.process_muon_syn_cooling_emission = 0
```

we tell the solver to account for muon energy losses due to synchrotron, but to ignore the resulting photon emission.

#### Switches for other physics processes

| Process | Switch                         | Values | Default |
|----------------------------|------------------|-------------------|-------|
| Phsyical escape | `sim.process_escape`                     |`0` (off) / `1` (on) | `1` (Note: escape rate depends on escape timescale and escape fractions)  
| Volume expansion | `sim.process_expansion`             |`0` (off) / `1` (on) | `1` (Note: expansion rate depends on expansion timescale) |
| Adiabatic cooling of charged particles | `sim.process_adiabatic_cooling`    |`0` (off) / `1` (on) | `1` (Note: cooling rate depends on expansion timescale) | 
| Pion decay | `sim.process_pion_decay`   |`0` (off) / `1` (on) | `1` (Note: necessary to estimate neutrino emission) |   
| Muon decay | `sim.process_muon_decay`   |`0` (off) / `1` (on) | `1` (Note: necessary to estiamte neutrino emission) |     
| Synchrotron self-absorption | `sim.process_ssa` |`0` (off) / `1` (on) | `1` |
| Include quantum synchrotron regime | `sim.process_quantum_syn` |`0` (off) / `1` (on) | `0` (Only relevant for strong magnetic fields) |

#### Switches for performance optimization

| Optimized process                | Switch                      | Value | Default | Description  |
|----------------------------|----------------------------|-------------------|-------|----------|
| Inverse Compton emission | `sim.optimize_compton`                 | `0` (off)/<br />`1` (on) | `1`            | Skip every second energy bin of target photons and emitted photons; neglect target photons with energy above the electron mass; limit minimum energy of emitted photons |
| Photon-photon pair production    | `sim.optimize_annihilation_pair_emission` | `0` (off)/<br />`1` (on) | `0` | Use 7-bin approximation for emitted pairs |
| Bethe-Heitler pair production            | `sim.optimize_bethe_heitler`      | `0` (off)/<br />`1` (on) | `0` | Skip every second energy bin of emitted pairs; neglect target photons with energy above the electron mass; limit minimum energy of interacting protons. |
| Photopion production                | `sim.optimize_photopion` | `0` (off)/<br />`1` (on) | `0`  | Skip every second energy bin of target photons and emitted photons; neglect target photons with energy above the electron mass |

As we can see, by default inverse Compton optimization is turned on because it works robustly under a variety of different conditions. In order to further reduce computing time other optimizewrs may be also switched on, in which case it is genreally advised to test the results for accuracy.

#### Physics parameters of proton-proton interactions

| Switch                      | Value | Default | Description  |
|----------------------------|---------------|-------|----------|
| `sim.pp_transition_energy_to_delta_approx` | E [GeV] | `100` | Proton energy below which the delta approximation is used  |
| `sim.pp_model_charged_pions`               | `0` (SIBYLL)/ `1` (QGSJET) | `0` | Model underlying charged pions from pp interactions        |
| `sim.pp_model_neutral_pions`               | `0` (SIBYLL)/ `1` (QGSJET)/ `2` (Geant4)/ `3` (Pythia8) | `0` | Model underlying neutral pions from pp interactions        |


#### Other switches

| Process | Switch                            | Value | Default |
| ------- | -------------------------------------------|---------------| ------------- |
| Trace photon components separately | `sim.process_parse_sed` |`0` (off) / `1` (on) | `0` |
| Set to 0 to turn off all proton-related processes | `sim.process_hadronic` |`0` (off) / `1` (on) | `1` | 
| Account for electrons and positrons separately (`0`) or together (`1`) | `sim.process_merge_positrons_into_electrons` |`0` (off) / `1` (on) | `0` |



### Old

### Synchrotron
- Electrons: Use `sim.process_esy` to turn on/off all electron synchrotron related processes. In detail, `sim.process_esyrad` controls whether electron synchrotron produces photons, `sim.process_esycool` whether electrons cool due to synchrotron and `sim.process_qsyn` is the switch for quantum synchrotron emission.
- Photons: `sim.process_ssa`
- Protons: Use `sim.process_psy` to turn on/off all proton synchrotron related processes. In detail, `sim.process_psyrad` controls whether proton synchrotron produces photons and  `sim.process_psycool` whether protons cool due to synchrotron emission.
- Muons: Use `sim.process_musy` to turn on/off all muon synchrotron related processes. In detail, `sim.process_musyrad` controls whether muons synchrotron produces photons and `sim.process_musycool` whether muons cool due to synchrotron emission.
- Pions: Use `sim.process_pisy` to turn on/off all muon synchrotron related processes. In detail,  `sim.process_pisyrad` controls whether muons synchrotron produces photons and `sim.process_pisycool` whether pions cool due to synchrotron emission.

In addition, `sim.SetHadronicSy` can be used to turn `sim.process_psy` = `sim.process_musy` = `sim.process_pisy` on or off.

### Inverse Compton

- Electrons: `sim.process_eic` `sim.process_eicrad` `sim.process_eiccool` `sim.process_eic_photonLoss`
- Optimization of the electron inverse Compton. `sim.process_eicrad_fast` `sim.eicrad_fast_n_photon_in` `sim.eicrad_fast_n_photon_out` `sim.eicrad_fast_photon_in_max` `sim.eicrad_fast_photon_out_min` 
- Protons: Use `sim.process_pic` to turn on/off all proton inverse Compton related processes. In detail, `sim.process_picrad` controls whether proton inverse Compton produces photons and `sim.process_piccool` whether protons cool due to inverse Compton scatterings.
- Muons: Use `sim.process_muic` to turn on/off all muon inverse Compton related processes. In detail, `sim.process_muicrad` controls whether muon inverse Compton produces photons and `sim.process_muiccool` whether muons cool due to inverse Compton scatterings.
- Pions: Use `sim.process_piic` to turn on/off all pion inverse Compton related processes. In detail, `sim.process_piicrad` controls whether pion inverse Compton produces photons and `sim.process_piiccool` whether pions cool due to inverse Compton scatterings.

In addition, `sim.SetHadronicIC` can be used to turn `sim.process_pic` = `sim.process_muic` = `sim.process_piic` on or off.

### Photo-pion production
- The overall multiplicative switch is `sim.process_pg`, used to turn the process on/off.
- `sim.process_pgrad`
- Optimization: `sim.process_pgrad_fast`  `sim.pgrad_fast_n_photon_in`  `sim.pgrad_fast_photon_in_max`
- `sim.process_pgcool`
- `sim.process_pg_photonLoss`

### Bethe-Heitler (photo-pair production)
- The overall multiplicative switch is `sim.process_bh`, used to turn the process on/off.
- `sim.process_bhrad` 
- Optimization: `sim.process_bhrad_fast` `sim.bhrad_fast_n_el_out` `sim.bhrad_fast_proton_in_min` `sim.bhrad_fast_photon_in_max`
- `sim.process_bhcool`

### Proton-Proton interaction


### $\gamma \gamma$-annihilation
- The overall multiplicative switch is `sim.process_pair`, used to turn the process on/off.
- `sim.process_pair_photonLoss`
- `sim.process_pair_feedback`
- Optimization: `sim.process_pair_feedback_8bin`

### Secondary decay
- Use `sim.process_sec_decay` to turn on/off all secondary decay processes.
- `sim.process_pi_decay`
- `sim.process_mu_decay`

### Expansion
- `sim.process_adi`
- `sim.process_exp`

### Injection and Escape
Escape:
- `sim.process_es`
- `sim.escape_type`
Injection:
- `sim.process_in`
- `sim.internal_inj_type`
- `sim.process_inext`

## Solver

- `sim.solver_threshold_cool_dom`
- `sim.solver_threshold_esc_dom`
- `sim.solver_threshold_matrix`
- `sim.solver_simpleqintegration`


## Miscallaneous

- `sim.process_parse_sed` is used to switch on the tracking of leptons and photons by process they originate from.
- `sim.process_hadronic` is a multiplicative switch that can switch off all hadronic processes.
- `sim.process_mergePositronsIntoElectrons` merges positrons and electrons in a single population. As electron-positrion annihilation is not included, this does not yield different results for synchrotron and inverse Compton emission of these populations.
- `sim.verbose`
- `sim.profile_timing`  . `sim.get_timing()`
- `sim.SetLepOptimizer` and `sim.SetHadOptimizer`
- `sim.estimate_max_energies`