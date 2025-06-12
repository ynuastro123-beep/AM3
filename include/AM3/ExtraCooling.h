/**
 * @file ExtraCooling.h
 * @date 2025-06-12
 * 
 * An additional cooling term from the user is stored in this class.
 * 
 */

#ifndef EXTRACOOLING_H
#define EXTRACOOLING_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

class ExtraCooling
{
  /**
 * This class contains additional particle cooling arrays for each species, allowing users to add their 
 * own energy-dependent energy-advection term (A in eq. 6 of Klinger et al. 2023).
 * 
 */
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    ExtraCooling(RunParams &rp, AM3Arrays &dat, bool verbose);
    bool verbose;

    std::vector<double>
        AExtraCoolE,    //! electron and positron cooling term
        AExtraCoolG,    //! photon cooling term
        AExtraCoolPRO,  //! proton cooling term
        AExtraCoolNTR,  //! neutron cooling term
        AExtraCoolNU,   //! neutrino cooling term
        AExtraCoolPipm, //! pion cooling term
        AExtraCoolMu;   //! muon cooling term

    void clear_internal_arrays(); //! clear internal arrays of extra cooling terms


};

#endif