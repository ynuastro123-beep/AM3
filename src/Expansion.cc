#include "AM3/Expansion.h"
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


// Expansion of the blob with t_exp = V/(dV/dt) 
// if the expansion is driven by the charged particles, then t_adi = 3 t_exp
Expansion::Expansion(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{  
}
double Expansion::get_t_adiabatic()
{
    return 3.0 * rp.expansion_timescale;
}
double Expansion::afExpLep()
{
    return 1.0 / (rp.expansion_timescale / T_SSC_CGS);  // in internal SSC units
}

double Expansion::afExpHad()
{
    return 1.0 / rp.expansion_timescale;  // in seconds
}
double Expansion::AAdiLep()
{
    return - 1.0 / (3.0 * rp.expansion_timescale / T_SSC_CGS);  // in internal SSC units
}

double Expansion::AAdiHad()
{
    return - 1.0 / (3.0 * rp.expansion_timescale);  // in seconds
}