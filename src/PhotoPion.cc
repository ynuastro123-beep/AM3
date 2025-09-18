#include "AM3/PhotoPion.h"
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




PhotoPion::PhotoPion(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
// PhotoPion: Handles P-Gamma 
// For P Gamma : Production of particles is implemented following Hümmer et al 2012 without additional assumptions
// IN addition to that: sink rates for protons (proton disappaerance rate) handled in addition -- afPG etc. Labelled sink coefficients
{
    // reinitialize_empty_kernels(1, 1, dat.nbins_pho_hadgrid);
    clear_internal_arrays();

    vec_of_res_pgr_opt.resize(dat.nbins_had, Eigen::VectorXf::Zero(28));
    vec_of_res_pgd_opt.resize(dat.nbins_had, Eigen::VectorXf::Zero(9 ));
    vec_of_res_pgm_opt.resize(dat.nbins_had, Eigen::VectorXf::Zero(14));

}

void PhotoPion::clear_internal_arrays()
{
    // pion source terms
    qpi0 = Eigen::VectorXd::Zero(dat.nbins_had);
    qpip = Eigen::VectorXd::Zero(dat.nbins_had);
    qpim = Eigen::VectorXd::Zero(dat.nbins_had);
    // proton/neutron cooling - source terms
    QPG_PROGen = Eigen::VectorXd::Zero(dat.nbins_had);
    QPG_NTRGen = Eigen::VectorXd::Zero(dat.nbins_had);
    // proton/neutron cooling - sink terms
    afPG_PRO = Eigen::VectorXd::Zero(dat.nbins_had);
    afPG_NTR = Eigen::VectorXd::Zero(dat.nbins_had);
    // photon loss term
    afPG_Rad = Eigen::VectorXd::Zero(dat.nbins_pho_hadgrid);
}


void PhotoPion::reinitialize_empty_kernels(
    int radfast, int radfast_n_photon_in, int radfast_photon_in_max)
{
    int n_photon_in = 1;
    int photon_in_max = dat.nbins_pho_hadgrid;

    if(radfast)
    {  // optimised version
        n_photon_in = radfast_n_photon_in;
        photon_in_max = radfast_photon_in_max;
    }
    update_dim_KERPGs(photon_in_max/n_photon_in);

    // cooling terms
    KER_FPGapn = std::make_shared<Eigen::MatrixXd>(
        Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_pho_hadgrid));
    KER_FPGara = std::make_shared<Eigen::MatrixXd>(
        Eigen::MatrixXd::Zero(dat.nbins_pho_hadgrid, dat.nbins_had));
}

void PhotoPion::initialize_kernels(
    int rad, int cool, int photonLoss,
    int radfast, int radfast_n_photon_in, int radfast_photon_in_max)
{
    if(rad)
    {
        int n_photon_in = 1;
        int photon_in_max = dat.nbins_pho_hadgrid;

        if(radfast)
        {  // optimised version
            n_photon_in = radfast_n_photon_in;
            photon_in_max = radfast_photon_in_max;
        }
        update_dim_KERPGs(photon_in_max/n_photon_in);

        if(verbose)
            std::cout<<"computing p-gamma to pion generation kernel. Using "
                "n_photon_in: " << n_photon_in << ", photon_in_max: " 
                << photon_in_max << std::endl;
        // baryonic resonances
        for (int it = 0; it < 28; it++)
        { // interaction channel

            double co = PhotoPion::IT1Er[it] * PhotoPion::IT1Bout[it] * PhotoPion::IT1G[it];

            for (int i = 0; i < dat.nbins_had; i++)
            {
                double gammap = dat.egrid_had[i] / massp;
                for (int j = 0; j < photon_in_max; j+=n_photon_in)
                    if (j<dat.nbins_pho_hadgrid) {
                        // cout << "i:" << i << "j:" << j << "it:" << it << std::endl;
                        (*voM_KER_PhotoPion_res_PiGen)[i](it,j/n_photon_in) = (float) (
                            co * fres(it, gammap * dat.egrid_had_photons[j]) );
                    }
                vec_of_res_pgr_opt[i](it)=0.0;
            }
        }

        // direct 
        for (int it = 0; it < 9; it++)
        {

            double co = 1.0;

            for (int i = 0; i < dat.nbins_had; i++)
            {

                double gammap = dat.egrid_had[i] / massp;

                for (int j = 0; j < photon_in_max; j+=n_photon_in)
                    if (j<dat.nbins_pho_hadgrid) {

                        (*voM_KER_PhotoPion_dir_PiGen)[i](it,j/n_photon_in) = (float) (
                            co * fdir(it, gammap * dat.egrid_had_photons[j]) );
                    }

                vec_of_res_pgd_opt[i](it)=0.0;
            }
        }

        // multi-pion production channel
        for (int it = 0; it < 14; it++)
        {

            double co = PhotoPion::IT3sig[it];

            for (int i = 0; i < dat.nbins_had; i++)
            {

                double gammap = dat.egrid_had[i] / massp;

                for (int j = 0; j < photon_in_max; j+=n_photon_in)

                    if (j<dat.nbins_pho_hadgrid) {
                        (*voM_KER_PhotoPion_multi_PiGen)[i](it,j/n_photon_in) = (float) (
                            co * fmult(it, gammap * dat.egrid_had_photons[j]) );
                    }
                vec_of_res_pgm_opt[i](it)=0.0;
            }
        }
    }

    int resa = 0;
    int resb = 28; // default total channels:28
    int dira = 0;
    int dirb = 9; // default total channels:9
    int mula = 0;
    int mulb = 14; // default total channels:14
    double co = c0 * dat.dlnE * mubarn;
    
    if(cool)
    {
        if(verbose)
            std::cout<<"computing p-gamma proton/neutron loss kernel" <<std::endl;
        for (int i = 0; i < dat.nbins_had; i++)
        { // the sink of proton and neutron

            for (int j = 0; j < dat.nbins_pho_hadgrid; j++)
            { // j = xphoton index in radiation axis

                double yg = (dat.egrid_had[i] / massp) * dat.egrid_had_photons[j];

                (*KER_FPGapn)(i,j) = 0.0;

                for (int it = resa; it < resb; it++)
                {

                    if (PhotoPion::IT1MpPRO[it] < 0.0001 && PhotoPion::IT1MpNTR[it] < 0.0001)
                        continue;
                    //two pions produced at those channels; the parent proton
                    // participate only once and therefore counted only once.
                    (*KER_FPGapn)(i,j) += (
                        PhotoPion::IT1Er[it] * PhotoPion::IT1Bout[it] * 
                        PhotoPion::IT1G[it] * fres(it, yg) * co);
                }

                for (int it = dira; it < dirb; it++)
                {

                    if (PhotoPion::IT2MpPRO[it] < 0.0001 && PhotoPion::IT2MpNTR[it] < 0.0001)
                        continue;

                    (*KER_FPGapn)(i,j) += fdir(it, yg) * co;
                }

                for (int it = mula; it < mulb; it++)
                {

                    if (PhotoPion::IT3MpPRO[it] < 0.0001 && PhotoPion::IT3MpNTR[it] < 0.0001)
                        continue;

                    (*KER_FPGapn)(i,j) += PhotoPion::IT3sig[it] * fmult(it, yg) * co;
                }
            }
        }
    }

    if(photonLoss)
    {
        if(verbose)
            std::cout<<"computing p-gamma photon loss kernel" <<std::endl;
        for (int j = 0; j < dat.nbins_pho_hadgrid; j++)
        { // for the sink of radiation

            for (int i = 0; i < dat.nbins_had; i++)
            {

                double yg = (dat.egrid_had[i] / massp) * dat.egrid_had_photons[j];

                for (int it = resa; it < resb; it++)
                {

                    if (PhotoPion::IT1MpPRO[it] < 0.0001 && PhotoPion::IT1MpNTR[it] < 0.0001)
                        continue;

                    (*KER_FPGara)(j,i) += (
                        PhotoPion::IT1Er[it] * PhotoPion::IT1Bout[it] *
                        PhotoPion::IT1G[it] * fres(it, yg) * co);
                }

                for (int it = dira; it < dirb; it++)
                {

                    if (PhotoPion::IT2MpPRO[it] < 0.0001 && PhotoPion::IT2MpNTR[it] < 0.0001)
                        continue;

                    (*KER_FPGara)(j,i) += fdir(it, yg) * co;
                }

                for (int it = mula; it < mulb; it++)
                {

                    if (PhotoPion::IT3MpPRO[it] < 0.0001 && PhotoPion::IT3MpNTR[it] < 0.0001)
                        continue;

                    (*KER_FPGara)(j,i) += PhotoPion::IT3sig[it] * fmult(it, yg) * co;
                }
            }
        }   
    }
}


void PhotoPion::update_dim_KERPGs(int photon_in_dim) {
    voM_KER_PhotoPion_res_PiGen = std::make_shared<std::vector<Eigen::MatrixXf>>(
        dat.nbins_had, Eigen::MatrixXf(28, photon_in_dim));
    voM_KER_PhotoPion_dir_PiGen = std::make_shared<std::vector<Eigen::MatrixXf>>(
        dat.nbins_had, Eigen::MatrixXf(9, photon_in_dim));
    voM_KER_PhotoPion_multi_PiGen = std::make_shared<std::vector<Eigen::MatrixXf>>(
        dat.nbins_had, Eigen::MatrixXf(14, photon_in_dim));
	// cout << "set KERPG (res, dir, multi) dims to: pi out " << dat.nbins_had << ", ph in " << photon_in_dim << std::endl;
}

void PhotoPion::Calc_PhotoPion_ProtonNeutronLoss()
{
    if(verbose)
            std::cout<<"computing photo-pion proton/neutron cooling term"<<std::endl;
    
    Eigen::VectorXd photons = Eigen::Map<Eigen::VectorXd, Eigen::Unaligned>(
        dat.photons_on_had_grid.data(), dat.photons_on_had_grid.size());
    afPG_PRO = (*KER_FPGapn) * photons; 
    afPG_NTR = afPG_PRO;
}

void PhotoPion::Calc_PhotoPion_PhotonLoss()
{
    if(verbose)
            std::cout<<"computing photo-pion photon loss term"<<std::endl;

    Eigen::VectorXd protons = Eigen::Map<Eigen::VectorXd, Eigen::Unaligned>(
        dat.protons.data(), dat.protons.size());
    Eigen::VectorXd neutrons = Eigen::Map<Eigen::VectorXd, Eigen::Unaligned>(
        dat.neutrons.data(), dat.neutrons.size());
    afPG_Rad = (*KER_FPGara) * (protons + neutrons);
}

void PhotoPion::Calc_PhotoPion_PhotonConvolution(int nphin, int phinmax)
{
    if(verbose)
            std::cout<<"computing photo-pion photon-convolution"<<std::endl;

    //=========== Compute photon convolution =============

    // needs to multiply by co = mubarn * c0 * dat.dlnE in the result

    //?const double EigenHa = nphin; // compensation factor for reduced resolution on input photon grid i

    EigenRN = 1.0e-50; // renormalize vector v_phot to ensure that the values can be covered by "float".
    for (int k = 0; k < phinmax; k += nphin)
        if (k<dat.nbins_pho_hadgrid) 
            EigenRN += dat.photons_on_had_grid[k];

    Eigen::VectorXf v_phot(phinmax / nphin);

    for (int k = 0; k < phinmax / nphin; k++)
        v_phot(k) = (float)(dat.photons_on_had_grid[nphin * k] / EigenRN);

    for (int i = 0; i < dat.nbins_had; i++)
    {
        vec_of_res_pgr_opt[i] = (*voM_KER_PhotoPion_res_PiGen)[i] * v_phot;
        vec_of_res_pgd_opt[i] = (*voM_KER_PhotoPion_dir_PiGen)[i] * v_phot;
        vec_of_res_pgm_opt[i] = (*voM_KER_PhotoPion_multi_PiGen)[i] * v_phot;
    }

}

void PhotoPion::Calc_PhotoPion_ProtonNeutronReinj(int nphin, int phinmax)
{
    if(verbose)
            std::cout<<"computing photo-pion proton/neutron reinjection term"<<std::endl;
    //========== Parameters ===============

    int resa = 0;
    int resb = 28; // 28; // default total channels:28
    int dira = 0;
    int dirb = 9; // 9; // default total channels:9
    int mula = 0;
    int mulb = 14; // 14; // default total channels:14

    double co = c0 * dat.dlnE * mubarn;

    //========== Initialization ===============
    
    for (int i = 0; i < dat.nbins_had; i++)
        QPG_PROGen(i) = QPG_NTRGen(i) = 0.0;

    //=========== Compute photon convolution =============
    const double EigenHa = nphin; // compensation factor for reduced resolution on input photon grid i

    //========== Resonances ===============
    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = resa; it < resb; it++)
    { // it = interaction type #

        double qq = log(IT1kai[it]) / dat.dlnE, pp = log(IT1kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // i = pion E in the logE bin, j = photon E

            double rco = co * EigenRN * EigenHa * vec_of_res_pgr_opt[i](it);

            int p_i = p + i;
            int p_i1 = p_i + 1;
            double npr = pr * rco;
            double vpr = (1.0 - pr) * rco;

            if (p_i >= 0 && p_i1 < dat.nbins_had)
            {

                QPG_PROGen[p_i] += vpr * (dat.protons[i] * IT1MpPRO[it] + dat.neutrons[i] * IT1MnPRO[it]);
                QPG_PROGen[p_i1] += npr * (dat.protons[i] * IT1MpPRO[it] + dat.neutrons[i] * IT1MnPRO[it]);

                QPG_NTRGen[p_i] += vpr * (dat.protons[i] * IT1MpNTR[it] + dat.neutrons[i] * IT1MnNTR[it]);
                QPG_NTRGen[p_i1] += npr * (dat.protons[i] * IT1MpNTR[it] + dat.neutrons[i] * IT1MnNTR[it]);
            }
        }
    }

    //========== DirectPion ===============

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = dira; it < dirb; it++)
    {

        double qq = log(IT2kai[it]) / dat.dlnE, pp = log(IT2kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // pion production

            double rco = co * EigenRN * EigenHa * vec_of_res_pgd_opt[i](it);

            int p_i = p + i;
            int p_i1 = p_i + 1;
            double npr = pr * rco;
            double vpr = (1.0 - pr) * rco;

            if (p_i >= 0 && p_i1 < dat.nbins_had)
            {

                QPG_PROGen[p_i] += vpr * (dat.protons[i] * IT2MpPRO[it] + dat.neutrons[i] * IT2MnPRO[it]);
                QPG_PROGen[p_i1] += npr * (dat.protons[i] * IT2MpPRO[it] + dat.neutrons[i] * IT2MnPRO[it]);

                QPG_NTRGen[p_i] += vpr * (dat.protons[i] * IT2MpNTR[it] + dat.neutrons[i] * IT2MnNTR[it]);
                QPG_NTRGen[p_i1] += npr * (dat.protons[i] * IT2MpNTR[it] + dat.neutrons[i] * IT2MnNTR[it]);
            }
        }
    }

    ////========== MultiPion ===============

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = mula; it < mulb; it++)
    { // it = interaction type #

        double qq = log(IT3kai[it]) / dat.dlnE, pp = log(IT3kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // i = pion E in the logE bin, j = photon

            double rco = co * EigenRN * EigenHa * vec_of_res_pgm_opt[i](it);

            int p_i = p + i;
            int p_i1 = p_i + 1;
            double npr = pr * rco;
            double vpr = (1.0 - pr) * rco;

            if (p_i >= 0 && p_i1 < dat.nbins_had)
            {

                QPG_PROGen[p_i] += vpr * (dat.protons[i] * IT3MpPRO[it] + dat.neutrons[i] * IT3MnPRO[it]);
                QPG_PROGen[p_i1] += npr * (dat.protons[i] * IT3MpPRO[it] + dat.neutrons[i] * IT3MnPRO[it]);

                QPG_NTRGen[p_i] += vpr * (dat.protons[i] * IT3MpNTR[it] + dat.neutrons[i] * IT3MnNTR[it]);
                QPG_NTRGen[p_i1] += npr * (dat.protons[i] * IT3MpNTR[it] + dat.neutrons[i] * IT3MnNTR[it]);
            }
        }
    }
}
void PhotoPion::Calc_PhotoPion_Rad(int nphin, int phinmax)
{
    if(verbose)
            std::cout<<"computing photo-pion pion-generation term"<<std::endl;
    //========== Parameters ===============

    int resa = 0;
    int resb = 28; // 28; // default total channels:28
    int dira = 0;
    int dirb = 9; // 9; // default total channels:9
    int mula = 0;
    int mulb = 14; // 14; // default total channels:14

    double co = c0 * dat.dlnE * mubarn;

    //========== Initialization ===============

    for (int i = 0; i < dat.nbins_had; i++)
        qpi0(i) = qpip(i) = qpim(i) = 0.0;

    //=========== Compute photon convolution =============
    const double EigenHa = nphin; // compensation factor for reduced resolution on input photon grid i

    //========== Resonances ===============

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = resa; it < resb; it++)
    { // it = interaction type #

        double qq = log(IT1kai[it]) / dat.dlnE, pp = log(IT1kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // i = pion E in the logE bin, j = photon E

            double rco = co * EigenRN * EigenHa * vec_of_res_pgr_opt[i](it);

            int qi = q + i;
            int qi1 = qi + 1;
            double nqr = qr * rco;
            double vqr = (1.0 - qr) * rco;

            //?int p_i = p + i;
            //?int p_i1 = p_i + 1;
            //?double npr = pr * rco;
            //?double vpr = (1.0 - pr) * rco;

            if (qi >= 0 && qi1 < dat.nbins_had)
            {

                qpi0[qi] += vqr * (dat.protons[i] * IT1MpPi0[it] + dat.neutrons[i] * IT1MnPi0[it]);
                qpi0[qi1] += nqr * (dat.protons[i] * IT1MpPi0[it] + dat.neutrons[i] * IT1MnPi0[it]);

                qpip[qi] += vqr * (dat.protons[i] * IT1MpPip[it] + dat.neutrons[i] * IT1MnPip[it]);
                qpip[qi1] += nqr * (dat.protons[i] * IT1MpPip[it] + dat.neutrons[i] * IT1MnPip[it]);

                qpim[qi] += vqr * (dat.protons[i] * IT1MpPim[it] + dat.neutrons[i] * IT1MnPim[it]);
                qpim[qi1] += nqr * (dat.protons[i] * IT1MpPim[it] + dat.neutrons[i] * IT1MnPim[it]);
            }
        }
    }

    //========== DirectPion ===============

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = dira; it < dirb; it++)
    {

        double qq = log(IT2kai[it]) / dat.dlnE, pp = log(IT2kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // pion production

            double rco = co * EigenRN * EigenHa * vec_of_res_pgd_opt[i](it);

            int qi = q + i; //?p_i = p + i;
            int qi1 = qi + 1;//?, p_i1 = p_i + 1;
            double nqr = qr * rco;//?, npr = pr * rco;
            double vqr = (1.0 - qr) * rco;//?, vpr = (1.0 - pr) * rco;

            if (qi >= 0 && qi1 < dat.nbins_had)
            {

                qpi0[qi] += vqr * (dat.protons[i] * IT2MpPi0[it] + dat.neutrons[i] * IT2MnPi0[it]);
                qpi0[qi1] += nqr * (dat.protons[i] * IT2MpPi0[it] + dat.neutrons[i] * IT2MnPi0[it]);

                qpip[qi] += vqr * (dat.protons[i] * IT2MpPip[it] + dat.neutrons[i] * IT2MnPip[it]);
                qpip[qi1] += nqr * (dat.protons[i] * IT2MpPip[it] + dat.neutrons[i] * IT2MnPip[it]);

                qpim[qi] += vqr * (dat.protons[i] * IT2MpPim[it] + dat.neutrons[i] * IT2MnPim[it]);
                qpim[qi1] += nqr * (dat.protons[i] * IT2MpPim[it] + dat.neutrons[i] * IT2MnPim[it]);
            }
        }
    }

    ////========== MultiPion ===============

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int it = mula; it < mulb; it++)
    { // it = interaction type #

        double qq = log(IT3kai[it]) / dat.dlnE, pp = log(IT3kaiPN[it]) / dat.dlnE;
        int q, p;
        double qr, pr;

        number_split(&q, &qr, qq, dat.dlnE);
        number_split(&p, &pr, pp, dat.dlnE);

        for (int i = 0; i < dat.nbins_had; i++)
        { // i = pion E in the logE bin, j = photon

            double rco = co * EigenRN * EigenHa * vec_of_res_pgm_opt[i](it);

            int qi = q + i; //?p_i = p + i;
            int qi1 = qi + 1; //?, p_i1 = p_i + 1;
            double nqr = qr * rco;//?, npr = pr * rco;
            double vqr = (1.0 - qr) * rco; //?, vpr = (1.0 - pr) * rco;

            if (qi >= 0 && qi1 < dat.nbins_had)
            {

                qpi0[qi] += vqr * (dat.protons[i] * IT3MpPi0[it] + dat.neutrons[i] * IT3MnPi0[it]);
                qpi0[qi1] += nqr * (dat.protons[i] * IT3MpPi0[it] + dat.neutrons[i] * IT3MnPi0[it]);

                qpip[qi] += vqr * (dat.protons[i] * IT3MpPip[it] + dat.neutrons[i] * IT3MnPip[it]);
                qpip[qi1] += nqr * (dat.protons[i] * IT3MpPip[it] + dat.neutrons[i] * IT3MnPip[it]);

                qpim[qi] += vqr * (dat.protons[i] * IT3MpPim[it] + dat.neutrons[i] * IT3MnPim[it]);
                qpim[qi1] += nqr * (dat.protons[i] * IT3MpPim[it] + dat.neutrons[i] * IT3MnPim[it]);
            }
        }
    }
}

// functions and tables from Hummer et al.2010 for kernels

double PhotoPion::fres(int it, double y)
{ // IT1Er[it]* IT1Bout[it] * IT1G[it] factored out
    return Theta(2.0 * y - IT1Er[it]) / (2.0 * y * y);
}

// step function for fres
double PhotoPion::Theta(double x)
{
    if (x >= 0.0)
        return 1.0;
    else
        return 0.0;
}

double PhotoPion::fmult(int it, double y)
{ // sigma factored out

    if (y < 0.5 * IT3Em[it])
        return 0.0;

    else if (y < 0.5 * IT3Ex[it] && y >= 0.5 * IT3Em[it])
        return 1.0 - IT3Em[it] * IT3Em[it] / (4.0 * y * y);

    else
        return (IT3Ex[it] * IT3Ex[it] - IT3Em[it] * IT3Em[it]) / (4.0 * y * y);
}

double PhotoPion::fdir(int it, double y)
{

    if (y < 0.5 * IT2Em[it])
        return 0.0;

    else if (y < 0.5 * IT2Ex[it] && y >= 0.5 * IT2Em[it])
        return (Idir(it, 2.0 * y) - Idir(it, IT2Em[it])) / (2.0 * y * y);

    else
        return (Idir(it, IT2Ex[it]) - Idir(it, IT2Em[it])) / (2.0 * y * y);
}

double PhotoPion::Idir(int it, double z)
{ // z = 2y
    double x = log10(0.5 * z);
    if (it < 3)
    {
        if (z < 0.17)
            return 0.0;
        else if (z >= 0.17 && z < 0.96)
            return 35.95 + 84.08 * x + 110.76 * x * x + 102.73 * x * x * x + 40.47 * x * x * x * x;
        else
            return 30.20 + 40.55 * x + 2.031 * x * x - 0.3879 * x * x * x + 0.02504 * x * x * x * x;
    }
    else
    {
        if (z < 0.4)
            return 0.0;
        else
            return -3.4083 + 16.2864 / z + 40.7160 * log(z);
    }
}





// The following contain the tables from Hümmer et al 2012 

// Table 3
// epsilon_r^IT,0
double PhotoPion::IT1Er[] = {
    0.34, 0.64, 0.64, 0.64, 0.75, 0.75, 0.75,
    0.75, 0.77, 1.03, 1.03, 1.03, 1.04, 1.04,
    1.04, 1.04, 1.05, 1.05, 1.05, 1.05, 1.45,
    1.45, 1.45, 1.45, 1.56, 1.56, 1.56, 1.56};

// B_out^IT
double PhotoPion::IT1Bout[] = {
    1.00, 0.67, 0.33, 0.33, 0.52, 0.42, 0.42,
    0.06, 0.45, 0.75, 0.14, 0.14, 0.64, 0.22,
    0.22, 0.14, 0.14, 0.55, 0.55, 0.31, 0.14,
    0.13, 0.13, 0.73, 0.37, 0.39, 0.39, 0.24};
// \hat{Gamma}^IT
double PhotoPion::IT1G[] = { // in micro barn; --> milli barn later
    66.69, 4.260, 4.260, 4.260, 27.01, 27.01, 27.01,
    27.01, 6.590, 3.190, 3.190, 3.190, 15.72, 15.72,
    15.72, 15.72, 21.68, 21.68, 21.68, 21.68, 3.030,
    3.030, 3.030, 3.030, 16.46, 16.46, 16.46, 16.46};
// \chi^IT
double PhotoPion::IT1kai[] = {
    0.22, 0.29, 0.14, 0.19, 0.31, 0.17, 0.18,
    0.22, 0.32, 0.35, 0.23, 0.17, 0.35, 0.24,
    0.17, 0.23, 0.35, 0.24, 0.16, 0.23, 0.38,
    0.29, 0.15, 0.23, 0.39, 0.30, 0.15, 0.23};
// ??
double PhotoPion::IT1kaiPN[] = {
    0.78, 0.71, 1.00, 0.67, 0.69, 1.00, 0.65,
    0.56, 0.68, 0.65, 1.00, 0.60, 0.65, 1.00,
    0.59, 0.54, 0.65, 1.00, 0.60, 0.54, 0.62,
    1.00, 0.56, 0.54, 0.61, 1.00, 0.55, 0.54};

//////////
// Initial proton
// M_\pi_0 
double PhotoPion::IT1MpPi0[] = {
    0.667, 0.333, 0.333, 0.333, 0.333, 0.333, 0.333,
    0.667, 0.333, 0.333, 0.333, 0.333, 0.333, 0.333,
    0.333, 0.667, 0.667, 0.067, 0.400, 0.333, 0.667,
    0.067, 0.400, 0.333, 0.667, 0.067, 0.400, 0.333};
// M_\pi_+
double PhotoPion::IT1MpPip[] = {
    0.333, 0.667, 0.167, 0.611, 0.667, 0.167, 0.611,
    1.000, 0.667, 0.667, 0.167, 0.611, 0.667, 0.167,
    0.611, 1.000, 0.333, 0.533, 0.422, 1.000, 0.333,
    0.533, 0.422, 1.000, 0.333, 0.533, 0.422, 1.000};
// M_\pi_-
double PhotoPion::IT1MpPim[] = {
    0.000, 0.000, 0.500, 0.056, 0.000, 0.500, 0.056,
    0.333, 0.000, 0.000, 0.500, 0.056, 0.000, 0.500,
    0.056, 0.333, 0.000, 0.400, 0.178, 0.667, 0.000,
    0.400, 0.178, 0.667, 0.000, 0.400, 0.178, 0.667};

///////////
// Initial neutron
// M_\pi_0 
double PhotoPion::IT1MnPi0[] = {
    0.667, 0.333, 0.333, 0.333, 0.333, 0.333, 0.333,
    0.667, 0.333, 0.333, 0.333, 0.333, 0.333, 0.333,
    0.333, 0.667, 0.667, 0.067, 0.400, 0.333, 0.667,
    0.067, 0.400, 0.333, 0.667, 0.067, 0.400, 0.333};
// M_\pi_+
double PhotoPion::IT1MnPip[] = {
    0.000, 0.000, 0.500, 0.056, 0.000, 0.500, 0.056,
    0.333, 0.000, 0.000, 0.500, 0.056, 0.000, 0.500,
    0.056, 0.333, 0.000, 0.400, 0.178, 0.667, 0.000,
    0.400, 0.178, 0.667, 0.000, 0.400, 0.178, 0.667};
// M_\pi_-
double PhotoPion::IT1MnPim[] = {
    0.333, 0.667, 0.167, 0.611, 0.667, 0.167, 0.611,
    1.000, 0.667, 0.667, 0.167, 0.611, 0.667, 0.167,
    0.611, 1.000, 0.333, 0.533, 0.422, 1.000, 0.333,
    0.533, 0.422, 1.000, 0.333, 0.533, 0.422, 1.000};

//////////
// ???
double PhotoPion::IT1MpPRO[] = {
    0.667, 0.333, 0.000, 0.778, 0.333, 0.000, 0.778,
    0.333, 0.333, 0.333, 0.000, 0.778, 0.333, 0.000,
    0.778, 0.333, 0.667, 0.000, 0.622, 0.667, 0.667,
    0.000, 0.622, 0.667, 0.667, 0.000, 0.622, 0.667};

double PhotoPion::IT1MpNTR[] = {
    0.333, 0.667, 0.000, 0.222, 0.667, 0.000, 0.222,
    0.667, 0.667, 0.667, 0.000, 0.222, 0.667, 0.000,
    0.222, 0.667, 0.333, 0.000, 0.378, 0.333, 0.333,
    0.000, 0.378, 0.333, 0.333, 0.000, 0.378, 0.333};

/////////
// ???
double PhotoPion::IT1MnPRO[] = {
    0.333, 0.667, 0.000, 0.222, 0.667, 0.000, 0.222,
    0.667, 0.667, 0.667, 0.000, 0.222, 0.667, 0.000,
    0.222, 0.667, 0.333, 0.000, 0.378, 0.333, 0.333,
    0.000, 0.378, 0.333, 0.333, 0.000, 0.378, 0.333};

double PhotoPion::IT1MnNTR[] = {
    0.667, 0.333, 0.000, 0.778, 0.333, 0.000, 0.778,
    0.333, 0.333, 0.333, 0.000, 0.778, 0.333, 0.000,
    0.778, 0.333, 0.667, 0.000, 0.622, 0.667, 0.667,
    0.000, 0.622, 0.667, 0.667, 0.000, 0.622, 0.667};


// Table 5
// epsilon_min^IT
double PhotoPion::IT2Em[] = {
    0.17, 0.56, 10.0, 0.4, 1.58, 10.0, 0.4, 1.58, 10.0};
// epsilon_max^IT
double PhotoPion::IT2Ex[] = {
    0.56, 10.0, 1.0e6, 1.58, 10.0, 1.0e6, 1.58, 10.0, 1.0e6};
// chi
double PhotoPion::IT2kai[] = {
    0.13, 0.05, 0.001, 0.08, 0.02, 0.001, 0.2, 0.2, 0.2};
// ??
double PhotoPion::IT2kaiPN[] = {
    0.87, 0.95, 0.999, 0.72, 0.78, 0.799, 1.00, 1.00, 1.00};
// Initial proton
// M_\pi_0
double PhotoPion::IT2MpPi0[] = {
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1667, 0.1667, 0.1667};
// M_\pi_+
double PhotoPion::IT2MpPip[] = {
    1.0, 1.0, 1.0, 0.25, 0.25, 0.25, 0.75, 0.75, 0.75};
// M_\pi_-
double PhotoPion::IT2MpPim[] = {
    0.0, 0.0, 0.0, 0.75, 0.75, 0.75, 0.0833, 0.0833, 0.0833};

// Initial neutron
// M_\pi_0
double PhotoPion::IT2MnPi0[] = {
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1667, 0.1667, 0.1667};
// M_\pi_+
double PhotoPion::IT2MnPip[] = {
    0.0, 0.0, 0.0, 0.75, 0.75, 0.75, 0.0833, 0.0833, 0.0833};
// M_\pi_-
double PhotoPion::IT2MnPim[] = {
    1.0, 1.0, 1.0, 0.25, 0.25, 0.25, 0.75, 0.75, 0.75};

// ???
double PhotoPion::IT2MpPRO[] = {
    0.000, 0.000, 0.000, 0.833, 0.833, 0.833, 0.0, 0.0, 0.0};
double PhotoPion::IT2MpNTR[] = {
    1.000, 1.000, 1.000, 0.167, 0.167, 0.167, 0.0, 0.0, 0.0};
double PhotoPion::IT2MnPRO[] = {
    1.000, 1.000, 1.000, 0.167, 0.167, 0.167, 0.0, 0.0, 0.0};
double PhotoPion::IT2MnNTR[] = {
    0.000, 0.000, 0.000, 0.833, 0.833, 0.833, 0.0, 0.0, 0.0};

// Table 6
// sigma
double PhotoPion::IT3sig[] = {
    60.0, 60.0, 85.0, 85.0, 120.0, 120.0, 120.0,
    120.0, 120.0, 120.0, 120.0, 120.0, 120.0, 120.0};
// epsilon_min^IT
double PhotoPion::IT3Em[] = {
    0.5, 0.5, 0.9, 0.9, 1.5, 1.5, 5.0, 5.0,
    50.0, 50.0, 500.0, 500.0, 5000.0, 5000.0};
// epsilon_max^IT
double PhotoPion::IT3Ex[] = {
    0.9, 0.9, 1.5, 1.5, 5.0, 5.0, 50.0, 50.0,
    500.0, 500.0, 5000.0, 5000.0, 5.0e6, 5.0e6};
// chi
double PhotoPion::IT3kai[] = {
    0.1, 0.4, 0.15, 0.35, 0.15, 0.35, 0.07,
    0.35, 0.02, 0.5, 0.007, 0.5, 0.002, 0.6};
// 1 - K
double PhotoPion::IT3kaiPN[] = {
    0.73, 1.00, 0.66, 1.00, 0.61, 1.00, 0.51,
    1.00, 0.55, 1.00, 0.56, 1.00, 0.56, 1.00};
// Initial proton
// M_\pi_0
double PhotoPion::IT3MpPi0[] = {
    0.32, 0.17, 0.42, 0.19, 0.59, 0.16, 1.38,
    0.16, 3.01, 0.20, 5.13, 0.27, 7.59, 0.26};
// M_\pi_+
double PhotoPion::IT3MpPip[] = {
    0.34, 0.29, 0.31, 0.35, 0.57, 0.21, 1.37,
    0.25, 2.86, 0.21, 4.68, 0.29, 6.80, 0.27};
// M_\pi_-
double PhotoPion::IT3MpPim[] = {
    0.04, 0.05, 0.07, 0.08, 0.30, 0.13, 1.11,
    0.23, 2.64, 0.14, 4.57, 0.12, 6.65, 0.13};

// Initial neutron
// M_\pi_0
double PhotoPion::IT3MnPi0[] = {
    0.32, 0.17, 0.42, 0.19, 0.59, 0.16, 1.38,
    0.16, 3.01, 0.20, 5.13, 0.27, 7.59, 0.26};
// M_\pi_+
double PhotoPion::IT3MnPip[] = {
    0.04, 0.05, 0.07, 0.08, 0.30, 0.13, 1.11,
    0.23, 2.64, 0.14, 4.57, 0.12, 6.65, 0.13};
// M_\pi_-
double PhotoPion::IT3MnPim[] = {
    0.34, 0.29, 0.31, 0.35, 0.57, 0.21, 1.37,
    0.25, 2.86, 0.21, 4.68, 0.29, 6.80, 0.27};


// ???
double PhotoPion::IT3MpPRO[] = {
    0.46, 0.00, 0.49, 0.00, 0.65, 0.00, 0.72,
    0.00, 0.71, 0.00, 0.72, 0.00, 0.71, 0.00};

double PhotoPion::IT3MpNTR[] = {
    0.54, 0.00, 0.51, 0.00, 0.35, 0.00, 0.28,
    0.00, 0.29, 0.00, 0.28, 0.00, 0.29, 0.00};

double PhotoPion::IT3MnPRO[] = {
    0.54, 0.00, 0.51, 0.00, 0.35, 0.00, 0.28,
    0.00, 0.29, 0.00, 0.28, 0.00, 0.29, 0.00};

double PhotoPion::IT3MnNTR[] = {
    0.46, 0.00, 0.49, 0.00, 0.65, 0.00, 0.72,
    0.00, 0.71, 0.00, 0.72, 0.00, 0.71, 0.00};

