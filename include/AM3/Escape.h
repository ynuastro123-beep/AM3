/**
 * @file Escape.h
 * @date 2023-06-17
 * 
 * Particle escape process (classes) and related function/variables are calculated in this file.
 * In the simulation, processes can be turned on/off via corresponding switches
 * 
 */

#ifndef ESCAPE_H
#define ESCAPE_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

class Escape
{
  /**
 * This class contains particle escape arrays and build-in escape models by 
 * providing spectral parameters.
 * 
 */
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    Escape(RunParams &rp, AM3Arrays &dat, bool verbose);
    bool verbose;

    std::vector<double>
        afescE,    //! electron and positron escape term, cf. eq. A73 of Klinger et al. 2023.
        afescG,    //! photon escape term, cf. eq. A73 of Klinger et al. 2023.
        afescPRO,  //! proton escape term, cf. eq. A73 of Klinger et al. 2023.
        afescNTR,  //! neutron escape term, cf. eq. A73 of Klinger et al. 2023.
        afescNU,   //! neutrino escape term, cf. eq. A73 of Klinger et al. 2023.
        afescPipm, //! pion escape term, cf. eq. A73 of Klinger et al. 2023.
        afescMu;   //! muon escape term, cf. eq. A73 of Klinger et al. 2023.

    double t_esc_R;

    void clear_internal_arrays(); //! clear internal arrays of escape terms

    // 
    void Clear_Escape_Lep(); //! make electrons and positrons not escape (same effect as setting rp.escape_fraction_leptons=0)
    void Clear_Escape_Phot(); //! make photons not escape (same effect as setting rp.escape_fraction_photons=0)
    void Clear_Escape_Proton(); //! make protons leptons not escape (same effect as setting rp.escape_fraction_leptons=0)
    void Clear_Escape_Neutron(); //! make neutrons not escape (same effect as setting rp.escape_fraction_neutrons=0)
    void Clear_Escape_Pipm(); //! make pions not escape (same effect as setting rp.escape_fraction_pions=0)
    void Clear_Escape_Mu(); //! make muons not escape (same effect as setting rp.escape_fraction_muons=0)
    void Clear_Escape_Nu(); //! make neutrinos not escape (same effect as setting rp.escape_fraction_neutrinos=0)

    // 
    void Calc_Escape_Lep(); /**<
      set escaping rate for electrons `afescE[i]` and positrons afescP (in SSC units) based on rp.escape_timescale and rp.escape_fraction_electrons
   */

    void Calc_Escape_Phot();/**<
      set escaping rate for photons `afescG[i]` (in SSC units) based on rp.escape_timescale and rp.escape_fraction_photons
    */

    void Calc_Escape_Proton();/**<
      set escaping rate for protons `afescPRO[i]` (s^-1) based on rp.escape_timescale and rp.escape_fraction_protons
   */

    void Calc_Escape_Neutron();/**<
      set escaping rate for neutrons, `afescNTR[i]` (s^-1) based on rp.escape_timescale and rp.escape_fraction_neutrons
   */

    void Calc_Escape_Pipm();/**<
      set escaping rate for pions (s^-1) based on rp.escape_timescale and rp.escape_fraction_pions
   */

    void Calc_Escape_Mu();/**<
      set escaping rate for muons (s^-1) based on rp.escape_timescale and rp.escape_fraction_muons
   */

    void Calc_Escape_Nu();/**<
      set escaping rate for neutrinos `afescNU[i]` (s^-1) based on rp.escape_timescale and rp.escape_fraction_neutrinos
   */

};

#endif