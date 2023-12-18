/**
 * @file Expansion.h
 * @date 2023-06-17
 * 
 * Energy losses of charged particles due to the expansion of blobs the region  and related function/variables 
 * are caluclated in this file.
 * In the simulation, processes can be turned on/off via corresponding switches
 */

#ifndef EXPANSION_H
#define EXPANSION_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


class Expansion
{
  /**
   * This class contains physical effect of blob adiabatic expansion 
   * for both leptonic and hadronic processes
   * Expansion time scale t_exp = V/(dV/dt)
   * Adiabatic time scale t_adi = 3 t_exp
   * 
   * Cf. eq. A60 and A61 of Klinger et al. 2023
   */
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    Expansion(RunParams &rp, AM3Arrays &dat, bool verbose);
    bool verbose;
    double get_t_adiabatic(); //! get adiabatic time in seconds
    double afExpLep();  //! Expansion rate for leptons in SSC units
    double afExpHad();  //! Expansion rate for hadrons [s^-1]
    double AAdiLep(); //! Adiabatic loss rate for leptons in SSC units
    double AAdiHad(); //! Adiabatic loss rate for hadrons [s^-1]
}; 

#endif