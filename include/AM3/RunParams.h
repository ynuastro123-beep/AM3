/**
 * @file runparams.h
 * @date 2023-03-14
 * Class controling the parameters that describe the radiation zone. 
 * 
 */
#ifndef RUNPARAMS_H
#define RUNPARAMS_H

#include "global_defs.h"
#include <vector>

class RunParams
{
  /**  Container for the parameters of the radiation zone.
   */
  public:
    RunParams();
    void Print_Params();
    double
        // initialized in constructor

        mag_field, // turbulent, magnetic field strength in Gauss

        // escape
        escape_timescale,
        escape_fraction_pairs,  // Confinement factor (fraction of escape timescale) for leptons
        escape_fraction_photons,  // Confinement factor (fraction of escape timescale) for photons
        escape_fraction_protons,  // Confinement factor (fraction of escape timescale) for protons
        escape_fraction_neutrons,  // Confinement factor (fraction of escape timescale) for neutrons
        escape_fraction_pions, // Confinement factor (fraction of escape timescale) for charged pions
        escape_fraction_muons, // Confinement factor (fraction of escape timescale) for muons
        escape_fraction_neutrinos, // Confinement factor (fraction of escape timescale) for neutrinos

        // expansion
        expansion_timescale, // expansion_timescale = V / (dV/dt). This controls the adiabatic cooling of charged particles and the density dilution 

        // acceleration
        electron_accel_factor_for_emax_estimate, // t_acc = eta * R_L/c = eta * E_el / (e*B*c)
        proton_accel_factor_for_emax_estimate, // t_acc = eta * R_L/c = eta * E_p / (e*B*c)
        estimated_electron_emax, // estimated maximum electron energy from acceleration calculation [eV]
        estimated_proton_emax, // estimated maximum proton energy from acceleration calculation [eV]

        // proton proton target density
        pp_target_proton_density, // number density of cold=thermal target protons [cm^-3]
        
        // internal injection related
        powerlaw_injection_electrons_volume,
        powerlaw_injection_electrons_luminosity, // total electron injection luminosity of the template power-law
        powerlaw_injection_electrons_emin,
        powerlaw_injection_electrons_ebreak,
        powerlaw_injection_electrons_emax,
        powerlaw_injection_electrons_index,      // index for power law, for broken power law = lower index
        powerlaw_injection_electrons_index_above_break, // for broken power law = higher index
        powerlaw_injection_electrons_cutoff_steepness,
        powerlaw_injection_protons_volume,
        powerlaw_injection_protons_luminosity, // total proton injection luminosity of the template power-law
        powerlaw_injection_protons_emin,
        powerlaw_injection_protons_ebreak,
        powerlaw_injection_protons_emax,
        powerlaw_injection_protons_index,      // index for power law, for broken power law = lower index
        powerlaw_injection_protons_index_above_break, // for broken power law = higher index
        powerlaw_injection_protons_cutoff_steepness,

        // Solver time step for all species
        dt, 

        // Regularisation
        REG;

};


#endif
