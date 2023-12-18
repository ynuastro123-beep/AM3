/**
 * @file Injection.h
 * @date 2023-06-17
 * 
 *  internal and external particle injections are calculated in this file.
 * 
 */

#ifndef INJECTION_H
#define INJECTION_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

class Injection
{
  private:
    const RunParams &rp;
    AM3Arrays &dat;
  public:
    Injection(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose;

    std::vector<double>
        inj_proton, inj_neutron,
        inj_piplus, inj_piminus, inj_pi0,
        inj_muminusleft, inj_muminusright, inj_muplusleft, inj_muplusright,
        inj_nue, inj_antinue, inj_numu, inj_antinumu,
        inj_electron,
        inj_positron,
        inj_photon; //! particle injection spectra dN/dlnE/dV

    void clear_internal_arrays(); //! clear external injection arrays

    void Calc_IN_Proton_None(); //! no proton injection
    void Calc_IN_Electron_None();  //! no electron injection

    void Calc_IN_Proton_powerlaw();/**
                                   * @brief Generate a broken power law hadron (proton) injection distribution EdN/dEdVdt
                                   * 
                                   * In the same spirit of the other Calc_ functions, this draws auomatically from internal 
                                   * parameter values that regulate injection. Only in this case, these parameter values are 
                                   * set by the user prior to calling Calc_IN_Proton_powerlaw:
                                   * RunParams::powerlaw_injection_protons_volume
                                   * RunParams::powerlaw_injection_protons_emin
                                   * RunParams::powerlaw_injection_protons_ebreak
                                   * RunParams::powerlaw_injection_protons_emax
                                   * RunParams::powerlaw_injection_protons_index
                                   * RunParams::powerlaw_injection_protons_index_above_break
                                   * RunParams::powerlaw_injection_protons_cutoff_steepness
                                   * RunParams::powerlaw_injection_protons_luminosity
                                   */

    
    void Calc_IN_Electron_powerlaw(); /**
                                   * @brief Generate a broken power law lepton (electron) injection distribution EdN/dEdVdt
                                   * 
                                   * In the same spirit of the other Calc_ functions, this draws auomatically from internal 
                                   * parameter values that regulate injection. Only in this case, these parameter values are 
                                   * set by the user prior to calling Calc_IN_Electron_powerlaw:
                                   * RunParams::powerlaw_injection_electrons_volume
                                   * RunParams::powerlaw_injection_electrons_emin
                                   * RunParams::powerlaw_injection_electrons_ebreak
                                   * RunParams::powerlaw_injection_electrons_emax
                                   * RunParams::powerlaw_injection_electrons_index
                                   * RunParams::powerlaw_injection_electrons_index_above_break
                                   * RunParams::powerlaw_injection_electrons_cutoff_steepness
                                   * RunParams::powerlaw_injection_electrons_luminosity
                                   */


};

#endif