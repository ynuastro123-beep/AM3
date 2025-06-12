#include "AM3/PhysicsHandler.h"

PhysicsHandler::PhysicsHandler(RunParams &rp, AM3Arrays &dat)
        : rp(rp), dat(dat),
          oAcc(rp, dat, false), 
          oPair(rp, dat, false), 
          oSyn(rp, dat, false),
          oComp(rp, dat, false), 
          oSynP(rp, dat, false), 
          oHadIC(rp, dat, false), 
          oBH(rp, dat, false),
          oPhotoPion(rp, dat, false), 
          oProtonProton(rp, dat, false), 
          oPionDec(rp, dat, false),
          oMuonDec(rp, dat, false),
          oExpansion(rp, dat, false), 
          oEscape(rp, dat, false),
          oInj(rp, dat, false),
          oExtraCool(rp, dat, false){};
