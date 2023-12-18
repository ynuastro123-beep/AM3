#include "AM3/HadronicInverseCompton.h"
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




HadIC::HadIC(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    reinitialize_empty_kernels(1, 1, 1);
}

void HadIC::clear_internal_arrays()
{
    epsilonPIC = Eigen::VectorXd::Zero(dat.nbins_pho);
    epsilonPiIC = Eigen::VectorXd::Zero(dat.nbins_pho);
    epsilonMuIC = Eigen::VectorXd::Zero(dat.nbins_pho);
}

void HadIC::reinitialize_empty_kernels(bool rad_P, bool rad_Pi, bool rad_Mu)
{
    if(rad_P)
    {
        // small step kernel for proton IC computation.
        deltaE_p = Eigen::VectorXi::Zero(dat.nbins_pho);
        jmax_p = Eigen::VectorXi::Ones(dat.nbins_pho) * dat.nbins_pho;

    }
    if(rad_Pi)
    {
        // small step kernel for proton IC computation.
        deltaE_pi = Eigen::VectorXi::Zero(dat.nbins_pho);
        jmax_pi = Eigen::VectorXi::Ones(dat.nbins_pho) * dat.nbins_pho;
    }
    if(rad_Mu)
    {
        // small step kernel for proton IC computation.
        deltaE_mu = Eigen::VectorXi::Zero(dat.nbins_pho);
        jmax_mu = Eigen::VectorXi::Ones(dat.nbins_pho) * dat.nbins_pho;
    }
}

void HadIC::initialize_kernels(bool rad_P, bool rad_Pi, bool rad_Mu)
{
    if(rad_P)
    {
        if(verbose)
            std::cout<<"computing proton IC rad. kernel (step approx.)"<<std::endl;
        // small step kernel for proton IC computation.
        for(int i=0; i<dat.nbins_had; i++)
        {
            double gp  = exp(i*dat.dlnE)/massp;
            int dEp = (int)(log(gp * gp ) / dat.dlnE);
            deltaE_p(i)  = dEp;
            int jmax1_p  = (int)(log(0.5 * massp/gp ) / dat.dlnE) + dat.ind_min_energy_pho_hadgrid; // KN cutoff
            jmax_p(i)  = (jmax1_p+dEp) > dat.nbins_pho ? dat.nbins_pho: (jmax1_p+dEp);
        }
    }
    if(rad_Pi)
    {
        if(verbose)
            std::cout<<"computing pion IC rad. kernel (step approx.)"<<std::endl;
        // small step kernel for proton IC computation.
        for(int i=0; i<dat.nbins_had; i++)
        {
            double gpi  = exp(i*dat.dlnE)/masspim;
            int dEpi = (int)(log(gpi * gpi ) / dat.dlnE);
            deltaE_pi(i)  = dEpi;
            int jmax1_pi  = (int)(log(0.5 * masspim/gpi ) / dat.dlnE) + dat.ind_min_energy_pho_hadgrid; // KN cutoff
            jmax_pi(i)  = (jmax1_pi+dEpi) > dat.nbins_pho ? dat.nbins_pho: (jmax1_pi+dEpi);
        }
    }
    if(rad_Mu)
    {
        if(verbose)
            std::cout<<"computing muon IC rad. kernel (step approx.)"<<std::endl;
        // small step kernel for proton IC computation.
        for(int i=0; i<dat.nbins_had; i++)
        {
            double gmu  = exp(i*dat.dlnE)/massmu;
            int dEmu = (int)(log(gmu * gmu ) / dat.dlnE);
            deltaE_mu(i)  = dEmu;
            int jmax1_mu  = (int)(log(0.5 * massmu/gmu ) / dat.dlnE) + dat.ind_min_energy_pho_hadgrid; // KN cutoff
            jmax_mu(i)  = (jmax1_mu+dEmu) > dat.nbins_pho ? dat.nbins_pho: (jmax1_mu+dEmu);
        }
    }
}


// Inverse compton radiation from all particles on hadronic grid

// 2020.06.12 SG : this function has been rewritten. Using proper delta-approximation.
// Correction: now it has a proper KN cutoff and normalization.

void HadIC::Calc_PIC() 
{
    if(verbose)
        std::cout<<"computing proton IC emission"<<std::endl;

    for (int i = 0; i < dat.nbins_pho; i++) epsilonPIC(i) = 0.0;

    double coeff_p  = c0 * sigmaT / (massp / masse) / (massp / masse);

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int j = 0; j < dat.nbins_pho; j++)
    {
        double z= 0.0;

        for(int i=0; i<dat.nbins_had; i++)
        {
            int dEp = deltaE_p(i);
            if (j<dEp or j>jmax_p(i)) continue;
            else
                z += dat.photons_on_had_grid[j - dEp] * dat.protons[i];
        }

        epsilonPIC(j) = z * dat.dlnE * coeff_p;
    }
}

void HadIC::Calc_PiIC() 
{
    if(verbose)
        std::cout<<"computing pion IC emission"<<std::endl;

    for (int i = 0; i < dat.nbins_pho; i++) epsilonPiIC(i) = 0.0;

    double coeff_pi  = c0 * sigmaT / (masspim / masse) / (masspim / masse);

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int j = 0; j < dat.nbins_pho; j++)
    {
        double z= 0.0;

        for(int i=0; i<dat.nbins_had; i++)
        {
            int dEpi = deltaE_pi(i);
            if (j<dEpi or j>jmax_pi(i)) continue;
            else
            {
                
                z += dat.photons_on_had_grid[j - dEpi] * (
                    dat.pion_plus[i] + dat.pion_minus[i]);
            }
                
        }

        epsilonPiIC(j) = z * dat.dlnE * coeff_pi;
    }
}

void HadIC::Calc_MuIC() 
{
    if(verbose)
        std::cout<<"computing muon IC emission"<<std::endl;

    for (int i = 0; i < dat.nbins_pho; i++) epsilonMuIC(i) = 0.0;

    double coeff_mu  = c0 * sigmaT / (massmu / masse) / (massmu / masse);

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int j = 0; j < dat.nbins_pho; j++)
    {
        double z= 0.0;

        for(int i=0; i<dat.nbins_had; i++)
        {
            int dEmu = deltaE_mu(i);
            if (j<dEmu or j>jmax_mu(i)) continue;
            else
            {
                double muons = (dat.muon_minus_left[i] + dat.muon_minus_right[i] +
                                dat.muon_plus_left[i] + dat.muon_plus_right[i]);
                z += dat.photons_on_had_grid[j - dEmu] * muons;
            }
                
        }

        epsilonMuIC(j) = z * dat.dlnE * coeff_mu;
    }
}

