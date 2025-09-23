#include "AM3/InverseCompton.h"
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


Comp::Comp(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    // reinitialize_empty_kernels(1, 1, 0, 1, dat.nbins_pho);
}

void Comp::clear_internal_arrays()
{
    aficG = Eigen::VectorXd::Zero(dat.nbins_pho);
    vec_of_res_opt.resize(dat.nbins_pho, Eigen::VectorXf::Zero(dat.nbins_lep));
}

void Comp::reinitialize_empty_kernels(
    bool rad_fast, 
    int n_photon_out, int photon_out_min, int n_photon_in, int photon_in_max
)
{
    // 1. optimisation: compute only every second out photon energy (k) and interpolate
    // 2. optimisation: use only every second in photon energy (i) only up to --dat.ind_min_energy_pho~1MeV (KN onset for electron at rest)
    // nout, nin, inmax
    // KER: phot_out k [kmin, dat.nbins_pho], el_in j [0, dat.nbins_lep], phot_in i [0, inmax/nin]

    // full grid for full kernel
    int nphotin = 1;
    int inmax = dat.index_BIN_KN;

    if(rad_fast)
    {
        // use simplified kernels
        nphotin = n_photon_in;
        inmax = photon_in_max;
    }
    // resets all values to 0
    update_dim_KERIC(dat.nbins_pho, inmax/nphotin);

    // total cross section (for e loss + for photon loss)
    // j = elec(in), i = xphot(in)
    KER_IC_s_tot = std::make_shared<Eigen::MatrixXd>(
        Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_lep));
}

void Comp::initialize_kernels(
    bool rad, bool photonLoss, bool rad_fast, 
    int n_photon_out, int photon_out_min, int n_photon_in, int photon_in_max)
{
    if(rad)
    {
        // 1. optimisation: compute only every second out photon energy (k) and interpolate
    // 2. optimisation: use only every second in photon energy (i) only up to --dat.ind_min_energy_pho~1MeV (KN onset for electron at rest)
    // nout, nin, inmax
    // KER: phot_out k [kmin, dat.nbins_pho], el_in j [0, dat.nbins_lep], phot_in i [0, inmax/nin]

    // full grid for full kernel
    int nphotout = 1;
    int nphotin = 1;
    int inmax = dat.index_BIN_KN;
    int outmin = 0;

    if(rad_fast)
    {
        // use simplified kernels
        nphotout = n_photon_out;
        nphotin = n_photon_in;
        inmax = photon_in_max;
        outmin = photon_out_min;
    }
    update_dim_KERIC(dat.nbins_pho, inmax/nphotin);
            
    if(verbose)
        std::cout<<"computing electron IC photon generation kernel. Using "
            "n_photon_out: " << n_photon_out << ", photon_out_min: " 
            << photon_out_min << ", n_photon_in: " 
            << n_photon_in << ", photon_in_max: " 
            << photon_in_max <<std::endl;

    double mp[100];
    for (int i = 0; i < 100; i++)
        mp[i] = exp((-0.5 + 0.01 * i) * dat.dlnE);

    for (int j = 0; j < dat.nbins_lep; j++) // el always dat.nbins_lep
    {
        double elec_in = dat.egrid_lep[j];
        for (int i = 0; i < inmax; i+=nphotin) // photon in
        {
            double phot_in = dat.egrid_pho[i]; //note BIN_KN

            double L = 2.0 * phot_in * elec_in;
            double kappa_max = 2.0 * L / (1.0 + 2.0 * L);
            double kappa_min = 0.5 * L / elec_in / elec_in;

            if (L < 0.001) // Thomson approximation
            {
                // cout << j << " " << i << " " << i/nphotin << std::endl;
                for (int k = outmin; k < dat.nbins_pho; k+=nphotout) // photon out
                {
                    if(k<dat.nbins_pho){
                        double kappa = dat.egrid_pho[k] / elec_in;
                        if (kappa_min < kappa && kappa < kappa_max)
                            (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = s_diff_th(phot_in, dat.egrid_pho[k], elec_in);
                    }
                    
                }
            }
            else if (0.001 <= L && L < 10.0) // transition Th-KN regime: full kernel
            {
                for (int k = outmin; k < dat.nbins_pho; k+=nphotout)
                {
                    if(k<dat.nbins_pho){
                        double kappa = dat.egrid_pho[k] / elec_in;
                        if (kappa_min < kappa && kappa < kappa_max)
                            (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = s_diff_full(phot_in, dat.egrid_pho[k], elec_in);
                    }
                }
            }
            else if (10.0 <= L && L < 1000.0) // KN regime: average over sub bins in outgoing photon energy
            {
                for (int k = outmin; k < dat.nbins_pho; k+=nphotout)
                {
                    if(k<dat.nbins_pho){
                        double kappa = dat.egrid_pho[k] / elec_in;
                        if (kappa_min < kappa)
                        {
                            if (-dat.ind_min_energy_pho + k <= j - 5)
                                (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = s_diff_full(phot_in, dat.egrid_pho[k], elec_in);
                            else if (-dat.ind_min_energy_pho + k <= j)
                            {
                                double y = 0.0;
                                for (int m = 0; m < 100; m++)
                                    y += s_diff_full(phot_in, dat.egrid_pho[k] * mp[m], elec_in);
                                (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = 0.01 * y;
                            }
                        }
                    }
                }
            }
            else
            {
                for (int k = std::max(1, outmin); k < dat.nbins_pho; k+=nphotout)
                {
                    if(k<dat.nbins_pho){
                        double kappa = dat.egrid_pho[k] / elec_in;
                        if (kappa_min < kappa)
                        {
                            if (-dat.ind_min_energy_pho + k < j)
                                (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = s_diff_full(phot_in, dat.egrid_pho[k], elec_in);
                            else if (-dat.ind_min_energy_pho + k == j)
                            {
                                (*voM_KER_IC_s_diffG)[k-1](j,i/nphotin) += s_diff_KN_L(phot_in, elec_in);
                                (*voM_KER_IC_s_diffG)[k](j,i/nphotin) += s_diff_KN_R(phot_in, elec_in);
                            }
                        }
                    }
                }
            }

            if (L > 2.0 * elec_in * elec_in - 0.5)
                for (int k = 0; k < dat.nbins_pho; k+=nphotout)
                    if(k<dat.nbins_pho)
                        (*voM_KER_IC_s_diffG)[k](j,i/nphotin) = 0.0;
        }
    }

    }
    if(photonLoss)
    {
        if(verbose)
            std::cout<<"computing IC photon loss kernel"<<std::endl;
        // total cross section (for e loss + for photon loss)
        for (int j = 0; j < dat.nbins_lep; j++)
        { // j = elec(in), i = xphot(in)
            for (int i = 0; i < dat.nbins_pho; i++)
            {

                double L = 2.0 * dat.egrid_pho[i] * dat.egrid_lep[j];
                if (L < 0.001)
                    (*KER_IC_s_tot)(i,j) = s_tot_th(L);
                else if (0.001 <= L && L <= 1000.0)
                    (*KER_IC_s_tot)(i,j) = s_tot_full(L);
                else
                    (*KER_IC_s_tot)(i,j) = s_tot_KN(L);
            }
        }
    }

}

void Comp::update_dim_KERIC(int k_phout_dim, int i_phin_dim) {
	voM_KER_IC_s_diffG = std::make_shared<std::vector<Eigen::MatrixXf>>(
        k_phout_dim, Eigen::MatrixXf(dat.nbins_lep, i_phin_dim) );
	// cout << "set KERIC dims to: ph out " << k_phout_dim << ", el in " << dat.nbins_lep << ", ph in " << i_phin_dim << std::endl;
}


// min electron energy kmin, reduce kernel grid by factor n
void Comp::Calc_IC_Phot_Rad(
    int nphotout, int nphotin, int inmax, int outmin,
    std::vector<std::reference_wrapper<std::vector<double>>> &V_phot_out_rate, 
    std::vector<std::reference_wrapper<std::vector<double>>> &V_elec_in,
    bool only_first_component)
{
    if (verbose)
    {
        cout << " Calculate IC Photon Emission term" << std::endl;
    }
    // to test if kernel pointers work
    // if (!voM_KER_IC_s_diffG) {
    //     std::cerr << "Kernel pointer is null!\n";
    // } else {
    //     std::cerr << "Kernel size: " << voM_KER_IC_s_diffG->size()
    //             << " use_count=" << voM_KER_IC_s_diffG.use_count() << "\n";
    // }

    int N_calc = V_phot_out_rate.size();
    if (only_first_component) N_calc = 1;

    for (int j=0; j<N_calc; j++)
        for (int i=0; i<dat.nbins_pho; i++)
            V_phot_out_rate[j].get()[i] = 0.0; 

    const double fac_dlnE_in = (double)nphotin; // compensation factor for reduced resolution on input photon grid i

    double EigenRN = 1.0e-50; // renormalize vector v_phot to ensure that the values can be covered by "float".
    for (int i=0; i < dat.nbins_pho; i++) EigenRN += dat.photons[i];

    // target photon for IC : total photon
    Eigen::VectorXf v_phot(inmax/nphotin);
    for(int i=0; i<inmax/nphotin; i++)
        if(i<dat.nbins_pho) 
            v_phot(i) = (float)(dat.photons[nphotin*i]/EigenRN);

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int k = outmin; k < dat.nbins_pho; k+=nphotout){
        if(k<dat.nbins_pho){

            vec_of_res_opt[k] = (*voM_KER_IC_s_diffG)[k] * v_phot; // Eigen matrix dot product

            int jmin = max(k - dat.ind_min_energy_pho, 0);

            std::vector <double> inner_sum (N_calc, 0.0);

            for(int m=0; m<N_calc; m++){
                for (int j = jmin; j<dat.nbins_lep; j++){
                    inner_sum[m] += vec_of_res_opt[k](j) * V_elec_in[m].get()[j];
                    }
                V_phot_out_rate[m].get()[k] = fac_dlnE_in * EigenRN * inner_sum[m] * (dat.dlnE * dat.dlnE * dat.egrid_pho[k]);
            }
        }
    }
    if(nphotout==2)  // interpolate
    {
        for(int m=0; m<N_calc; m++)
        {
            for (int k = outmin; k < dat.nbins_pho-1; k++) // the grids whose indices are odd are filled by interpolation on log scale.
            {
                if (k%2==0) continue;
                if (k>=dat.nbins_pho) continue;

                if (V_phot_out_rate[m].get()[k-1]<0.0 or V_phot_out_rate[m].get()[k+1]<0.0 ) continue;

                V_phot_out_rate[m].get()[k] = exp(0.5*(log(V_phot_out_rate[m].get()[k-1])+log(V_phot_out_rate[m].get()[k+1])));
            }
        }
    }
    else if(nphotout>2) {
        cout << "in Comp::Calc_IC_Phot_Rad_reducedKernel interpolation for n_photon_out>2 not implemented!" << std::endl;
    }
}

double Comp::s_diff_th(double e, double z, double g)
{

    double L = 2.0 * g * e;
    double K = z / g;
    double R = K / L;
    double a1 = (R - 2.0) * (R + 1.0);
    double a2 = -2.0 * R * log(0.5 * R);
    double a3 = -0.75 / g / L;

    double Kmax = 2.0 * L / (1.0 + 2.0 * L);

    if (K < Kmax)
        return a3 * (a1 + a2);
    else
        return 0.0;
}

double Comp::s_diff_full(double e, double z, double g)
{

    double L = 2.0 * g * e;
    double K = z / g;
    double K_ = 1.0 - K;
    double R = K / L;

    double a1 = (R - 2.0 + 2.0 * K) * (R + 1.0 + 0.5 * K * K - K);
    double a2 = -2.0 * K_ * R * log(0.5 * R / K_);
    double a3 = -0.75 / g / L / K_ / K_;

    double Kmax = 2.0 * L / (1.0 + 2.0 * L);

    if (K < Kmax)
        return a3 * (a1 + a2);
    else
        return 0.0;
}

double Comp::s_diff_KN_L(double e, double g)
{
    double a1 = 0.375 / dat.dlnE / g / g / e;
    double a2 = 1.0 / (1.0 - dat.dlnE);
    return a1 * a2;
}

double Comp::s_diff_KN_R(double e, double g)
{
    double a1 = 0.375 / dat.dlnE / g / g / e;
    double a2 = log(dat.dlnE * g * e) + 2.0 * log(2.0) - 2.0;
    return a1 * a2;
}









// photon loss terms
void Comp::Calc_IC_Phot_Loss()
{    
    if (verbose)
    {
        cout << " Calculate IC photon loss" << std::endl;
    }
    for (int i = 0; i < dat.nbins_pho; i++) aficG(i) = 0.0;
    
    Eigen::VectorXd pairs = Eigen::Map<const Eigen::VectorXd, Eigen::Unaligned>(
                                dat.pairs.data(), dat.pairs.size());
    
    aficG = dat.dlnE * ((*KER_IC_s_tot) * pairs); 
}


double Comp::s_tot_th(double L)
{ //L=2ge
    return 1.0 - 1.333333 * L;
}

double Comp::s_tot_full(double L)
{
    double a1 = -2.0 * L * (4.0 + 9.0 * L + L * L);
    double a2 = (4.0 + L) * (1.0 + 2.0 * L) * (1.0 + 2.0 * L) * log(1.0 + 2.0 * L);
    double a3 = 4.0 * L * (1.0 + 2.0 * L) * polylog(-2.0 * L);
    double a4 = 0.375 / L / L / L / (1.0 + 2.0 * L);

    return a4 * (a1 + a2 + a3);
}

double Comp::s_tot_KN(double L)
{
    return 0.75 * (log(2.0 * L) - 0.5) / L;
}




