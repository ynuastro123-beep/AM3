#include "AM3/ExtraCooling.h"



ExtraCooling::ExtraCooling(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    // init all to 0
    clear_internal_arrays();
}

void ExtraCooling::clear_internal_arrays()
{
    AExtraCoolE.resize(dat.nbins_lep);
    std::fill(AExtraCoolE.begin(), AExtraCoolE.end(), 0.);
    AExtraCoolG.resize(dat.nbins_pho);
    std::fill(AExtraCoolG.begin(), AExtraCoolG.end(), 0.);
    AExtraCoolPRO.resize(dat.nbins_had);
    std::fill(AExtraCoolPRO.begin(), AExtraCoolPRO.end(), 0.);
    AExtraCoolNTR.resize(dat.nbins_had);
    std::fill(AExtraCoolNTR.begin(), AExtraCoolNTR.end(), 0.);
    AExtraCoolPipm.resize(dat.nbins_had);
    std::fill(AExtraCoolPipm.begin(), AExtraCoolPipm.end(), 0.);
    AExtraCoolMu.resize(dat.nbins_had);
    std::fill(AExtraCoolMu.begin(), AExtraCoolMu.end(), 0.);
    AExtraCoolNU.resize(dat.nbins_nu);
    std::fill(AExtraCoolNU.begin(), AExtraCoolNU.end(), 0.);
}

