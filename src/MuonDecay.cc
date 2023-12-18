#include "AM3/MuonDecay.h"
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

MuonDecay::MuonDecay(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose), mu_decay_s(2.1969811e-6)
{
    clear_internal_arrays();
}

void MuonDecay::clear_internal_arrays()
{
    NUeGen_mu = Eigen::VectorXd::Zero(dat.nbins_nu);
    NUeAGen_mu = Eigen::VectorXd::Zero(dat.nbins_nu);
    NUmGen_mu = Eigen::VectorXd::Zero(dat.nbins_nu);
    NUmAGen_mu = Eigen::VectorXd::Zero(dat.nbins_nu);
    
    QMU2EGen_mu = Eigen::VectorXd::Zero(dat.nbins_lep);
    QMU2PGen_mu = Eigen::VectorXd::Zero(dat.nbins_lep);
}
void MuonDecay::reinitialize_empty_kernels()
{
    // muon to electron
    KER_FMU2E = Eigen::MatrixXd::Zero(dat.nbins_lep, dat.nbins_had);
    // charged pion to muon + neutrino
    KER_FNU1p = Eigen::MatrixXd::Zero(dat.nbins_nu, dat.nbins_had);
    KER_FNU1m = Eigen::MatrixXd::Zero(dat.nbins_nu, dat.nbins_had);
    KER_FNU2p = Eigen::MatrixXd::Zero(dat.nbins_nu, dat.nbins_had);
    KER_FNU2m = Eigen::MatrixXd::Zero(dat.nbins_nu, dat.nbins_had);
}

void MuonDecay::initialize_kernels()
{
    if(verbose)
        std::cout<<"computing muon decay to neutrino kernels"<<std::endl;
    // neutrinos from muon decays
    for (int i = 0; i < dat.nbins_nu; i++)
    {
        for (int j = 0; j < dat.nbins_had; j++)
        {
            double r = dat.egrid_nu[i] / dat.egrid_had[j];
            KER_FNU1p(i,j) = r * FNU1(r, +1.0);
            KER_FNU1m(i,j) = r * FNU1(r, -1.0);
            KER_FNU2p(i,j) = r * FNU2(r, +1.0);
            KER_FNU2m(i,j) = r * FNU2(r, -1.0);

        }
    }
    
    if(verbose)
        std::cout<<"computing muon decay to e+/- kernels"<<std::endl;
    // muon to electron
    for (int i = 0; i < dat.nbins_lep; i++)
    {
        for (int j = 0; j < dat.nbins_had; j++)
        {
            double r = dat.egrid_had_leptons[i] / dat.egrid_had[j];
            KER_FMU2E(i,j) = r * FMU2E(r);
        }
    }
}

void MuonDecay::Calc_MUtoNU(
    const std::vector<double> &MmL, const std::vector<double> &MpL,
    const std::vector<double> &MmR, const std::vector<double> &MpR)
{
    if (verbose)
        std::cout << "computing muon decay to neutrinos terms" << std::endl;
    Eigen::ArrayXd tdec = Eigen::Map<Eigen::ArrayXd, Eigen::Unaligned>(
        dat.egrid_had.data(), dat.egrid_had.size()) / massmu*mu_decay_s;

    Eigen::VectorXd mu_ml = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        MmL.data(), MmL.size()) / tdec;
    Eigen::VectorXd mu_pl = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
                                MpL.data(), MpL.size()) /
                            tdec;
    Eigen::VectorXd mu_mr = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
                                MmR.data(), MmR.size()) /
                            tdec;
    Eigen::VectorXd mu_pr = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
                                MpR.data(), MpR.size()) /
                            tdec;


    NUeAGen_mu = dat.dlnE * (KER_FNU2p * mu_ml + KER_FNU2m * mu_mr);
    NUeGen_mu = dat.dlnE * (KER_FNU2m * mu_pl + KER_FNU2p * mu_pr);
    NUmAGen_mu = dat.dlnE * (KER_FNU1m * mu_pl + KER_FNU1p * mu_pr);
    NUmGen_mu = dat.dlnE * (KER_FNU1p * mu_ml + KER_FNU1m * mu_mr);
}

void MuonDecay::Calc_MUtoE(
    const std::vector<double> &MmL, const std::vector<double> &MpL,
    const std::vector<double> &MmR, const std::vector<double> &MpR)
{
    if(verbose)
        std::cout<<"computing muon decay to pairs terms"<<std::endl;
    Eigen::ArrayXd mu_ml = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        MmL.data(), MmL.size());
    Eigen::ArrayXd mu_pl = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        MpL.data(), MpL.size());
    Eigen::ArrayXd mu_mr = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        MmR.data(), MmR.size());
    Eigen::ArrayXd mu_pr = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        MpR.data(), MpR.size());

    Eigen::ArrayXd tdec = Eigen::Map<Eigen::ArrayXd, Eigen::Unaligned>(
        dat.egrid_had.data(), dat.egrid_had.size()) / massmu*mu_decay_s;

    Eigen::VectorXd total_mup_rate = ((mu_pl + mu_pr) / tdec);
    Eigen::VectorXd total_mum_rate = ((mu_ml + mu_mr) / tdec);

    QMU2PGen_mu = dat.dlnE * KER_FMU2E * total_mup_rate; 
    QMU2EGen_mu = dat.dlnE * KER_FMU2E * total_mum_rate;
}

// kernels below

// muon neutrinos
double MuonDecay::FNU1(double x, double h)
{
    if (x > 1.0 || x < 0.0)
        return 0.0;
    else
        return (5.0 / 3.0 - 3.0 * x * x + 4.0 * x * x * x / 3.0) + h * (-1.0 / 3.0 + 3.0 * x * x - 8.0 * x * x * x / 3.0);
}

// electron neutrinos
double MuonDecay::FNU2(double x, double h)
{
    if (x > 1.0 || x < 0.0)
        return 0.0;
    else
        return (2.0 - 6.0 * x * x + 4.0 * x * x * x) + h * (2.0 - 12.0 * x + 18.0 * x * x - 8.0 * x * x * x);
}


double MuonDecay::FMU2E(double x)
{
    if (x <= 0.0 || x > 1.00001)
        return 0.0;
    else
        return 1.3333 * (1.0 - x * x * x);
}
