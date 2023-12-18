#include "AM3/Escape.h"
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


Escape::Escape(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    // init all to 0
    clear_internal_arrays();
}

void Escape::clear_internal_arrays()
{
    Clear_Escape_Lep();
    Clear_Escape_Phot();
    Clear_Escape_Proton();
    Clear_Escape_Neutron();
    Clear_Escape_Pipm();
    Clear_Escape_Mu();
    Clear_Escape_Nu();
}

// No escape 
void Escape::Clear_Escape_Lep()
{
    afescE.resize(dat.nbins_lep);
    std::fill(afescE.begin(), afescE.end(), 0.);
}
void Escape::Clear_Escape_Phot()
{
    afescG.resize(dat.nbins_pho);
    std::fill(afescG.begin(), afescG.end(), 0.);
}
void Escape::Clear_Escape_Proton()
{
    afescPRO.resize(dat.nbins_had);
    std::fill(afescPRO.begin(), afescPRO.end(), 0.);
}
void Escape::Clear_Escape_Neutron()
{
    afescNTR.resize(dat.nbins_had);
    std::fill(afescNTR.begin(), afescNTR.end(), 0.);
}
void Escape::Clear_Escape_Pipm()
{
    afescPipm.resize(dat.nbins_had);
    std::fill(afescPipm.begin(), afescPipm.end(), 0.);
}
void Escape::Clear_Escape_Mu()
{
    afescMu.resize(dat.nbins_had);
    std::fill(afescMu.begin(), afescMu.end(), 0.);
}
void Escape::Clear_Escape_Nu()
{
    afescNU.resize(dat.nbins_nu);
    std::fill(afescNU.begin(), afescNU.end(), 0.);
}

// Simple escape alpha = esacpe_timescale / escape_fraction
void Escape::Calc_Escape_Lep()
{
    if(verbose)
        std::cout<<"computing pair escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_lep; i++)
    {
        afescE[i] = T_SSC_CGS * rp.escape_fraction_pairs / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Phot()
{
    if(verbose)
        std::cout<<"computing photon escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_pho; i++)
    {
        afescG[i] = T_SSC_CGS * rp.escape_fraction_photons / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Proton()
{
    if(verbose)
        std::cout<<"computing proton escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_had; i++) 
    {
        afescPRO[i] = rp.escape_fraction_protons / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Neutron()
{
    if(verbose)
        std::cout<<"computing neutron escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_had; i++) 
    {
        afescNTR[i] = rp.escape_fraction_neutrons / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Pipm()
{
    if(verbose)
        std::cout<<"computing pion escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_had; i++)
    {
        afescPipm[i] = rp.escape_fraction_pions / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Mu()
{
    if(verbose)
        std::cout<<"computing muon escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_had; i++) 
    {
        afescMu[i] = rp.escape_fraction_muons / rp.escape_timescale;
    }
}

void Escape::Calc_Escape_Nu()
{
    if(verbose)
        std::cout<<"computing neutrino escape term"<<std::endl;
    for (int i = 0; i < dat.nbins_nu; i++) 
    {
        afescNU[i] = rp.escape_fraction_neutrinos / rp.escape_timescale;
    }
}


