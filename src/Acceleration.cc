#include "AM3/Acceleration.h"
#include "AM3/math.h"
#include "AM3/consts.h"

#include "omp.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include <numeric>

using std::cout;
using std::max;
using std::min;


// Acceleration time scale for maximum energy
Acc::Acc(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{ // note that the diffusion coefficient  = 0.5*g*g/tacc;
    k_acc = statcol * c0 *erg_GeV;
}


double Acc::AAClepBohm(int i){
    return k_acc * rp.mag_field / (rp.electron_accel_factor_for_emax_estimate* dat.egrid_lep[i]*masse) * T_SSC_CGS; 
}


double Acc::AAChadBohm(int i){ 
    return k_acc * rp.mag_field / rp.proton_accel_factor_for_emax_estimate / dat.egrid_had[i]; 
}
