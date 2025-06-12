/**
 * @file PhysicsHandler.h
 * @date 2023-04-17
 * 
 * All physical processes (classes) and related function/variables are summarized and included in this file.
 * In the simulation, processes can be turned on/off via corresponding switches defined in SimulationManager.h
 * 
 * The physical processes include:
 *    - Columb interaction
 *    - Gamma-gamma electron-positron pairs
 *    - Adiabatic  of the simulation region (and corresponding energy losses by charged particles)
 *    - Electron synchrotron and inverse Compton
 *    - Proton synchrotron
 *    - Hadronic processes (BH, p-gamma)
 *    - Particle injection/escape
 * 
 * To setup the simulation, the first step is to provide parameter via `class RunParams`, define
 * working data class `AM3Arrays` and physics class `PhysicsHandler`. Then turn on/off the physics 
 * processes via switches `process_XXX = 1/0`. The simulization can be initialized by calling the 
 * function `kernel_init(sim, ph)` with the objects of `SimulationManager` and `PhysicsHandler` 
 * as arguments. 
 * 
 */

#ifndef PHYSICSHANDLER_H
#define PHYSICSHANDLER_H
 
#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"
#include "Acceleration.h"
#include "BetheHeitler.h"
#include "Escape.h"
#include "ExtraCooling.h"
#include "Expansion.h"
#include "HadronicSynchrotron.h"
#include "HadronicInverseCompton.h"
#include "Injection.h"
#include "InverseCompton.h"
#include "MuonDecay.h"
#include "PairProduction.h"
#include "PionDecay.h"
#include "PhotoPion.h"
#include "ProtonProton.h"
#include "Synchrotron.h"

class PhysicsHandler
{
  /**
   * Container for the physical processes
   * 
   * After creating the object of class of `PhysicsHandler`, pass to the constructor the objects of class `RunParams` and class `AM3Arrays`.
   */
  public:
    PhysicsHandler(RunParams &rp, AM3Arrays &dat);
    RunParams &rp; //!< Object of class `RunParams`, initialized by the constructor. The class is defined in runparams.h
    AM3Arrays &dat; //!< Object of class `AM3Arrays`, initialized by the constructor. The class is defined in runparams.h

    Acc oAcc; //!< Object of class `Acc`. The class is defined in Acceleration.h
    Pair oPair; //!< Object of class `Pair`. The class is defined in PairProduction.h
    Syn oSyn; //!< Object of class `Syn`. 
    Comp oComp; //!< Object of class `Comp`. 
    SynP oSynP; //!< Object of class 'SynP'
    HadIC oHadIC; //!< Object of class `HadIC`.
    BetheHeitler oBH; //!< Object of class `BetheHeitler.
    PhotoPion oPhotoPion; //!< Object of class `PhotoPion`.
    ProtonProton oProtonProton; //!< Object of class `ProtonProton`.
    PionDecay oPionDec; //!< Object of class `PionDecay`.
    MuonDecay oMuonDec; //!< Object of class `MuonDecay`.
    Expansion oExpansion; //!< Object of class `Expansion`.
    Escape oEscape; //!< Object of class `Escape`.
    Injection oInj; //!< Object of class `Injection`.
    ExtraCooling oExtraCool; //!< Object of class `ExtraCooling`.
};


#endif
