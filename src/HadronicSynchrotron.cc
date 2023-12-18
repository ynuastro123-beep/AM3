#include "AM3/HadronicSynchrotron.h"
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


SynP::SynP(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    reinitialize_empty_kernels();

    b_gauss = rp.mag_field;
}

void SynP::clear_internal_arrays()
{
    epsilonsyP = Eigen::VectorXd::Zero(dat.nbins_pho);
    epsilonsyPi = Eigen::VectorXd::Zero(dat.nbins_pho);
    epsilonsyMu = Eigen::VectorXd::Zero(dat.nbins_pho);
}
void SynP::reinitialize_empty_kernels()
{
    KER_PsyP = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_had);
    KER_PsyPi = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_had);
    KER_PsyMu = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_had);
}
void SynP::initialize_kernels(bool rad_P, bool rad_Pi, bool rad_Mu)
{
    
    if (rad_P)
    {  // proton synchrotron radiation kernel
        if(verbose)
            std::cout<<"computing proton syn. rad. kernel"<<std::endl;
        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_had; j++)
            {
                KER_PsyP(i,j) = syn_kernel_ultrarel(
                    dat.egrid_had_photons[i], dat.egrid_had[j], massp);
            }
    }
    if (rad_Pi)
    {  // pion synchrotron radiation kernel
        if(verbose)
            std::cout<<"computing pion syn. rad. kernel"<<std::endl;
        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_had; j++)
            {
                KER_PsyPi(i, j) = syn_kernel_ultrarel(
                    dat.egrid_had_photons[i], dat.egrid_had[j], masspip);
            }
    }
    if (rad_Mu)
    {  // muon synchrotron radiation kernel
        if(verbose)
            std::cout<<"computing muon syn. rad. kernel"<<std::endl;
        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_had; j++)
            {
                KER_PsyMu(i, j) = syn_kernel_ultrarel(
                    dat.egrid_had_photons[i], dat.egrid_had[j], massmu);
            }
    }

}



// Below until Calc_SY : Cooling coefficients for protons due to synchrotron. For muons and pions: cooling terms in new solver (analytical!)
double SynP::syn_kernel_ultrarel(double x, double pe, double mass) // x in GeV
{ //Proton synchrotron;
    double b_crit = 4.41e13;
    double norm = (3.0 * 1.732 / mathpi) * sigmaT * c0 * b_gauss * b_crit / (8.0 * mathpi) * erg_GeV / mass;
    double b_dimless = b_gauss/b_crit;
    // B_crit ~ m^2
    double xbar =  x * mass / (3.0 * pe*pe * b_dimless * masse/mass * masse/mass);


    // using the approximation of Finke, Dermer, Boettcher 2008, ApJ 686,181

    if(2*xbar < 1e-2)
    {
        return norm * 1.80842 * pow(xbar, 0.33333) * pow(2, -0.6666667);
    }
    else if (2*xbar >= 1e-2 and 2*xbar < 1)
    {
        double y = log10(2.*xbar);
        double A0 = -0.35775237;
        double A1 = -0.83695385 * pow(y, 1);
        double A2 = -1.1449608 * pow(y, 2);
        double A3 = -0.68137283 * pow(y, 3);
        double A4 = -0.22754737 * pow(y, 4);
        double A5 = -0.031967334 * pow(y, 5); 
        return norm * pow(10, A0 + A1 + A2 + A3 + A4 + A5) / 2.;
    }
    else if (2*xbar >= 1 and 2*xbar < 10)
    {
        double y = log10(2.*xbar);
        double A0 = -0.35842494;
        double A1 = -0.79652041 * pow(y, 1);
        double A2 = -1.6113032 * pow(y, 2);
        double A3 = 0.26055213 * pow(y, 3);
        double A4 = -1.6979017 * pow(y, 4);
        double A5 = 0.032955035 * pow(y, 5); 
        return norm * pow(10, A0 + A1 + A2 + A3 + A4 + A5) / 2.;
    }
    else if (2*xbar >= 10 and 2*xbar < 100)
    {
        return norm * mathpi/4. * exp(-2.*xbar) * (1. - 99./162. /2./xbar);
    }
    else
    {
        return 0.;
    }
}


// Calculate Synchrtron radiation from protons
void SynP::Calc_SY_PRO()
{ // i is measured in the radiation[i] axis.
    if(verbose)
        std::cout<<"computing proton syn emission"<<std::endl;
    
    Eigen::VectorXd protons = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        dat.protons.data(), dat.protons.size());
    epsilonsyP = dat.dlnE * (KER_PsyP*protons);

}
// Calculate Synchrtron radiation from pions
void SynP::Calc_SY_Pi()
{ // i is measured in the radiation[i] axis.
    if(verbose)
        std::cout<<"computing pion IC emission"<<std::endl;
    
    Eigen::VectorXd pip = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        dat.pion_plus.data(), dat.pion_plus.size());
    Eigen::VectorXd pim = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        dat.pion_minus.data(), dat.pion_minus.size());

    epsilonsyPi = dat.dlnE * (KER_PsyPi*(pip + pim));
}

// Calculate Synchrtron radiation from muons
void SynP::Calc_SY_Mu()
{ // i is measured in the radiation[i] axis.
    if(verbose)
        std::cout<<"computing muon IC emission"<<std::endl;
    
    Eigen::VectorXd muons = (
        Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
            dat.muon_plus_left.data(), dat.muon_plus_left.size())
        + Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
            dat.muon_plus_right.data(), dat.muon_plus_right.size())
        + Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
            dat.muon_minus_left.data(), dat.muon_minus_left.size())
        + Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
            dat.muon_minus_right.data(), dat.muon_minus_right.size())
    );

    epsilonsyMu = dat.dlnE * (KER_PsyMu*muons);
}