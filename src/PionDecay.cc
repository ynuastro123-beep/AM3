#include "AM3/PionDecay.h"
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

PionDecay::PionDecay(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose),
    charged_pion_decay_s(2.6033e-8), neutral_pion_decay_s(8.52e-17)
{
    clear_internal_arrays();
}

void PionDecay::clear_internal_arrays()
{
    MpLGen = Eigen::VectorXd::Zero(dat.nbins_had);
    MpRGen = Eigen::VectorXd::Zero(dat.nbins_had);
    MmLGen = Eigen::VectorXd::Zero(dat.nbins_had);
    MmRGen = Eigen::VectorXd::Zero(dat.nbins_had);

    NUmGen_pi = Eigen::VectorXd::Zero(dat.nbins_had);
    NUmAGen_pi = Eigen::VectorXd::Zero(dat.nbins_had);
    
    QPI2GGen = Eigen::VectorXd::Zero(dat.nbins_pho);
}
void PionDecay::reinitialize_empty_kernels()
{
    // charged pion to muon
    KER_FMU1 = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);
    KER_FMU2 = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);
    // charged pion to neutrino
    KER_FPi2NU = Eigen::MatrixXd::Zero(dat.nbins_nu, dat.nbins_had);
    // neutral pion to 2 photon
    KER_FPi2G = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_had);
}

void PionDecay::initialize_kernels()
{
    if(verbose)
        std::cout<<"computing charged pion decay to muon + neutrino kernels"<<std::endl;
    // charged pion to muon + neutrino
    for (int i = 0; i < dat.nbins_had; i++)
    {
        for (int j = 0; j < dat.nbins_had; j++)
        {
            double r = dat.egrid_had[i] / dat.egrid_had[j];
            KER_FMU1(i,j) = r * FMu1(r);
            KER_FMU2(i,j) = r * FMu2(r);
        }
    }

    for (int i = 0; i < dat.nbins_nu; i++)
    {
        for (int j = 0; j < dat.nbins_had; j++)
        {
            double r = dat.egrid_nu[i] / dat.egrid_had[j];
            KER_FPi2NU(i,j) = r * FPi2NU(r);
        }
    }
    
    if(verbose)
        std::cout<<"computing pi0 decay to gamma kernel"<<std::endl;
    // neutral pion to 2 photon
    for (int i = 0; i < dat.nbins_pho; i++)
    {
        for (int j = 0; j < dat.nbins_had; j++)
        {
            double r = dat.egrid_had_photons[i] * 2.0 / (
                dat.egrid_had[j] + dat.egrid_had[j + 1]);
            KER_FPi2G(i,j) = r * FPi2G(r);
        }
    }
}

void PionDecay::Calc_PItoMU(
    const std::vector<double> &Pip, const std::vector<double> &Pim)
{
    if(verbose)
        std::cout<<"computing pion decay to muon term"<<std::endl;
    Eigen::ArrayXd tdec = Eigen::Map<Eigen::ArrayXd, Eigen::Unaligned>(
        dat.egrid_had.data(), dat.egrid_had.size()) /
        masspip * charged_pion_decay_s;

    Eigen::VectorXd pion_plus = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        Pip.data(), Pip.size())/ tdec;
    Eigen::VectorXd pion_minus = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        Pim.data(), Pim.size())/ tdec;

    MpRGen = dat.dlnE * KER_FMU1 * pion_plus;
    MmLGen = dat.dlnE * KER_FMU1 * pion_minus;
    MpLGen = dat.dlnE * KER_FMU2 * pion_plus;
    MmRGen = dat.dlnE * KER_FMU2 * pion_minus;
}

void PionDecay::Calc_PItoNU(const std::vector<double> &Pip, const std::vector<double> &Pim)
{
    if(verbose)
        std::cout<<"computing pion decay to neutrino term"<<std::endl;
    Eigen::ArrayXd tdec = Eigen::Map<Eigen::ArrayXd, Eigen::Unaligned>(
        dat.egrid_had.data(), dat.egrid_had.size()) / masspip*charged_pion_decay_s;

    Eigen::VectorXd pion_plus = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        Pip.data(), Pip.size()) / tdec;
    Eigen::VectorXd pion_minus = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        Pim.data(), Pim.size()) / tdec;

    NUmGen_pi = dat.dlnE * KER_FPi2NU * pion_plus;
    NUmAGen_pi = dat.dlnE * KER_FPi2NU * pion_minus;
}

void PionDecay::Calc_PItoG(const std::vector<double> & QPI0)
{
    if(verbose)
        std::cout<<"computing pion_0 decay to gamma term"<<std::endl;
    Eigen::VectorXd pi0 = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        QPI0.data(), QPI0.size());
    QPI2GGen = dat.dlnE * KER_FPi2G * pi0;
}


// kernels below

double PionDecay::FMu1(double x)
{

    double rpi = massmu * massmu / masspip / masspip;

    if (x >= 1.0 || x < rpi)
        return 0.0;
    else
        return rpi * (1.0 - x) / (1.0 - rpi) / (1.0 - rpi) / x;
}

double PionDecay::FMu2(double x)
{

    double rpi = massmu * massmu / masspip / masspip;

    if (x >= 1.0 || x < rpi)
        return 0.0;
    else
        return (x - rpi) / (1.0 - rpi) / (1.0 - rpi) / x;
}

double PionDecay::FPi2NU(double x)
{

    double rpi = massmu * massmu / masspip / masspip;

    if (x < 0.0 || x > 1.0 - rpi)
        return 0.0;
    else
        return 1.0 / (1.0 - rpi);
}

double PionDecay::FPi2G(double x)
{
    if (x <= 0.0 || x > 1.00001)
        return 0.0;
    else
        return 2.0; //multiplicity included here
}
