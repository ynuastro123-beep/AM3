#include "AM3/Injection.h"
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


Injection::Injection(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    // set all to 0
    clear_internal_arrays();
}

void Injection::clear_internal_arrays()
{
    // Clear arrays of "external" (i.e. injected) particles

    inj_proton.resize(dat.nbins_had);
    std::fill(inj_proton.begin(), inj_proton.end(), 0.);
    inj_neutron.resize(dat.nbins_had);
    std::fill(inj_neutron.begin(), inj_neutron.end(), 0.);

    inj_piplus.resize(dat.nbins_had);
    std::fill(inj_piplus.begin(), inj_piplus.end(), 0.);
    inj_piminus.resize(dat.nbins_had);
    std::fill(inj_piminus.begin(), inj_piminus.end(), 0.);
    inj_pi0.resize(dat.nbins_had);
    std::fill(inj_pi0.begin(), inj_pi0.end(), 0.);

    inj_muminusleft.resize(dat.nbins_had);
    std::fill(inj_muminusleft.begin(), inj_muminusleft.end(), 0.);
    inj_muplusleft.resize(dat.nbins_had);
    std::fill(inj_muplusleft.begin(), inj_muplusleft.end(), 0.);
    inj_muminusright.resize(dat.nbins_had);
    std::fill(inj_muminusright.begin(), inj_muminusright.end(), 0.);
    inj_muplusright.resize(dat.nbins_had);
    std::fill(inj_muplusright.begin(), inj_muplusright.end(), 0.);

    inj_nue.resize(dat.nbins_nu);
    std::fill(inj_nue.begin(), inj_nue.end(), 0.);
    inj_antinue.resize(dat.nbins_nu);
    std::fill(inj_antinue.begin(), inj_antinue.end(), 0.);
    inj_numu.resize(dat.nbins_nu);
    std::fill(inj_numu.begin(), inj_numu.end(), 0.);
    inj_antinumu.resize(dat.nbins_nu);
    std::fill(inj_antinumu.begin(), inj_antinumu.end(), 0.);

    inj_electron.resize(dat.nbins_lep);
    std::fill(inj_electron.begin(), inj_electron.end(), 0.);
    inj_positron.resize(dat.nbins_lep);
    std::fill(inj_positron.begin(), inj_positron.end(), 0.);

    inj_photon.resize(dat.nbins_pho);
    std::fill(inj_photon.begin(), inj_photon.end(), 0.);
}


// TEMPLATE POWER-LAW INJECTION TERMS FOR PROTONS AND ELECTRONS

void Injection::Calc_IN_Electron_powerlaw()
{
    if(verbose)
        std::cout<<"computing electron injection spectrum"<<std::endl;

    double volume = rp.powerlaw_injection_electrons_volume;
    int imin = dat.eV_to_lep_grid_index(rp.powerlaw_injection_electrons_emin);
    int imid = dat.eV_to_lep_grid_index(rp.powerlaw_injection_electrons_ebreak);
    int imax = dat.eV_to_lep_grid_index(rp.powerlaw_injection_electrons_emax);
    double pl_idx = rp.powerlaw_injection_electrons_index;
    double ph_idx = rp.powerlaw_injection_electrons_index_above_break;
    double exp_steep = rp.powerlaw_injection_electrons_cutoff_steepness;
    double lum = rp.powerlaw_injection_electrons_luminosity;

    double pidxm1_low = pl_idx - 1;
    double pidxm1_high = ph_idx - 1;

    double integral = 0.;
    double mec2_eV = 0.510998e6;
    double Gamma_mid = rp.powerlaw_injection_electrons_ebreak / mec2_eV;
    double Gamma_max = rp.powerlaw_injection_electrons_emax / mec2_eV;

    for (int i = 0; i < dat.nbins_lep; i++)
    {
        double log_cutoff = pow(dat.egrid_lep[i]/Gamma_max, exp_steep);

        if(i<max(imin, 1)) 
        {
            inj_electron[i] = 0.;
        }
        else if (i<=imid)
        {
            inj_electron[i] = (
                pow(dat.egrid_lep[i]/Gamma_mid, -pidxm1_low) * exp(-log_cutoff));
        }
        else
        {
            inj_electron[i] = (
                pow(dat.egrid_lep[i]/Gamma_mid, -pidxm1_high) * exp(-log_cutoff));
        }
        integral += dat.dlnE * dat.egrid_lep[i] * inj_electron[i];
    }
    // lum/volume: [erg/(s cm^3)] -> conversion factor: L^3 * T / E
    double L_density = lum / volume * erg_GeV / masse / Rate_SSC_CGS;
    
    for (int i = 0; i < dat.nbins_lep; i++)
        inj_electron[i] *= L_density / integral;

}


void Injection::Calc_IN_Proton_powerlaw()
{
    if(verbose)
        std::cout<<"computing proton injection spectrum"<<std::endl;

    double volume = rp.powerlaw_injection_protons_volume;
    int imin = dat.eV_to_had_grid_index(rp.powerlaw_injection_protons_emin);
    int imid = dat.eV_to_had_grid_index(rp.powerlaw_injection_protons_ebreak);
    int imax = dat.eV_to_had_grid_index(rp.powerlaw_injection_protons_emax);
    double pl_idx = rp.powerlaw_injection_protons_index;
    double ph_idx = rp.powerlaw_injection_protons_index_above_break;
    double exp_steep = rp.powerlaw_injection_protons_cutoff_steepness;
    double lum = rp.powerlaw_injection_protons_luminosity;

    double pidxm1_low = pl_idx - 1;
    double pidxm1_high = ph_idx - 1;


    double integral = 0.;
    double Emid_GeV = rp.powerlaw_injection_protons_ebreak / 1e9;
    double Emax_GeV = rp.powerlaw_injection_protons_emax / 1e9;

    for (int i = 0; i < dat.nbins_had; i++)
    {
        double log_cutoff = pow(dat.egrid_had[i]/Emax_GeV, exp_steep);

        if(i<max(imin, 1)) 
        {
            inj_proton[i] = 0.;
        }
        else if (i<=imid)
        {
            inj_proton[i] = (
                pow(dat.egrid_had[i]/Emid_GeV, -pidxm1_low) * exp(-log_cutoff));
        }
        else
        {
            inj_proton[i] = (
                pow(dat.egrid_had[i]/Emid_GeV, -pidxm1_high) * exp(-log_cutoff));
        }
        integral += dat.dlnE * dat.egrid_had[i] * inj_proton[i];
    }
    // lum/volume: [erg/(s cm^3)] -> conversion factor: erg -> GeV
    double L_density = lum / volume * erg_GeV;
    
    for (int i = 0; i < dat.nbins_had; i++)
        inj_proton[i] *= L_density / integral;

}




