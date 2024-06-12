#include "AM3/Synchrotron.h"
#include "AM3/math.h"
#include "AM3/consts.h"

#include "omp.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include <numeric>

#include <gsl/gsl_sf_bessel.h>

using std::cout;
using std::max;
using std::min;


// Synchrotron cooling 

Syn::Syn(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    b_gauss = rp.mag_field;

    // define constants in unit system
    double mass_GeV = masse;

    double h_GeVs = 4.131870326679899e-24;
    double lambC = h_GeVs * c0 / mass_GeV / L_SSC_CGS;
    coeff_abs = pow(lambC, 3) / 8 / mathpi;
}
void Syn::clear_internal_arrays()
{
    afsyG.resize(dat.nbins_pho);
    std::fill(afsyG.begin(), afsyG.end(), 0.);
}


void Syn::reinitialize_empty_kernels()
{
    // resize kernel
    KER_PsyU = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_lep);
}

void Syn::initialize_kernels(bool qsyn)
{
    if(qsyn)
    {
        if(verbose)
            std::cout<<"computing qsyn e+/- kernel"<<std::endl;

        # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_lep; j++)
                KER_PsyU(i,j) = Q_Qsyn_avg(dat.egrid_lep[j], dat.egrid_pho[i], dat.dlnE, 6) * T_SSC_CGS;
        }

    else
    {
        if(verbose)
            std::cout<<"computing classical e+/- kernel"<<std::endl;

        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_lep; j++)
                KER_PsyU(i,j) = syn_kernel_ultrarel(dat.egrid_pho[i], dat.egrid_lep[j]);
    }
}

double Syn::syn_kernel_ultrarel(double x, double g)
{ //Ultra Relativistic

    double b_crit = 4.41e13;
    double b_dimless = b_gauss / b_crit;
    double b_nat = 8.14e-16 * b_gauss;
    double b_ub_nat = b_nat * b_nat / (8.0 * mathpi);
    double norm = (1.65399 / b_dimless) * b_ub_nat;

    double xbar = x / (3.0 * g * g * b_dimless);

    if(2*xbar < 4e-3)
    {
        return norm * 1.80842 * pow(xbar, 0.33333) * pow(2, -0.6666667);
    }
    else if (2*xbar >= 4e-3 and 2*xbar < 1)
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
    // above using the approximation of Finke, Dermer, Boettcher 2008, ApJ 686,181

    // full Bessel function kernel (slow)
    // double u = bessel_k13(xbar);
    // double v = bessel_k43(xbar);
    // return norm * xbar * xbar * (u * v - 0.6 * xbar * (v * v - u * u));

}


double Syn::I_Qsyn_mu_1(double mu, double b_ratio, double gamma_e, double epsilon)
{ // = BP87 (5), first term RHS

    double ksi0 = 1.5 * b_ratio * gamma_e;
    double epsilon_c = 1.5 * b_ratio * gamma_e * gamma_e;
    double x0 = epsilon / epsilon_c;
    double x = x0 / sqrt(1.0-mu*mu);
    double ksi = ksi0 * sqrt(1.0-mu*mu);

    double z = x/(1.0-x*ksi);

    if(z<=0.0) 
    {
        return 0.0;
    }
    else
    {
        double y1 = z>1.0e3 ? 0.0 : int_bessel_k53(z); // to prevent underflow

        return x0 * y1;
    }
}

double Syn::I_Qsyn_mu_2(double mu, double b_ratio, double gamma_e, double epsilon)
{ // = BP87 (5), second term RHS

    double ksi0 = 1.5 * b_ratio * gamma_e;
    double epsilon_c = 1.5 * b_ratio * gamma_e * gamma_e;
    double x0 = epsilon / epsilon_c;
    double x = x0 / sqrt(1.0-mu*mu);
    double ksi = ksi0 * sqrt(1.0-mu*mu);

    double z = x/(1.0-x*ksi);

    if(z<=0.0) 
    {
        return 0.0;
    }
    else
    {
        double y2 = z>1.0e2 ? 0.0 : x*ksi*ksi*z*gsl_sf_bessel_Knu(2.0/3.0, z);

        return x0 * y2;
    }
}


double Syn::I_Qsyn_avg(double b_ratio, double gamma_e, double epsilon, const double bin_width, const int N_INTG)
{
    double eta_0 = 1.5 * b_ratio * gamma_e;

    double I_K53 = 0.5 * rk4_1d(I_Qsyn_mu_1, -0.99, 0.99, N_INTG, b_ratio, gamma_e, epsilon);

    double I_K23 = 0.5 * rk4_1d(I_Qsyn_mu_2, -0.99, 0.99, N_INTG, b_ratio, gamma_e, epsilon);

    double last_bin_avg = (pow(eta_0 * bin_width,2.0/3.0) * 2.712 - 4.947)/bin_width/(2.0*eta_0);

    double alpha_e = 1.0-epsilon/gamma_e;
    
    if(eta_0>5.0e2 and alpha_e > -0.2*bin_width and alpha_e < 0.8*bin_width) 

        return I_K53 + last_bin_avg;

    else 

        return I_K53 + I_K23;
}


double Syn::Q_Qsyn_avg(double gamma_e, double epsilon, const double bin_width, const int N_INTG)
{

    double b_crit = 4.41e13;
    double b_dimless = b_gauss / b_crit;
    double nu_0 = 1.235e20;
    double alpha_0 = 1.0/137.0;

    return sqrt(3.0) * nu_0 * alpha_0 * b_dimless * I_Qsyn_avg( b_dimless, gamma_e, epsilon,  bin_width, N_INTG); 
}


void Syn::Calc_SY_Phot_Sink()
{
    if(verbose)
        std::cout<<"computing pair syn self-abs"<<std::endl;
    std::fill(afsyG.begin(), afsyG.end(), 0.);

    vector<double> EPX(dat.nbins_lep, 0.0); // gamma^2 d/dgamma [gamma^{-2} dn/dgamma ]
    for(int j=1; j<dat.nbins_lep-1; j++){
        EPX[j] = (6.0*dat.pairs[j]-(dat.pairs[j+1]-dat.pairs[j-1]) / dat.dlnE) / dat.egrid_lep[j] / 2.;
    } 
    EPX[0] = EPX[dat.nbins_lep-1] = 0.0;

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int i = 0; i < dat.nbins_pho; i++)
    {
        double x = 0.0;

        for (int j = 1; j < dat.nbins_lep - 1; j++) x += KER_PsyU(i,j) * EPX[j];

        afsyG[i] = coeff_abs * dat.dlnE * x / dat.egrid_pho[i] / dat.egrid_pho[i];
        afsyG[i] = (afsyG[i] > 0 ? afsyG[i] : 0.0);
    }
}

void Syn::Calc_SY_Phot_Emit(
    std::vector<std::reference_wrapper<std::vector<double>>> &V_phot_out_rate, 
    std::vector<std::reference_wrapper<std::vector<double>>> &V_elec_in,
    bool only_first_component)
{
    if(verbose)
        std::cout<<"computing pair syn emission"<<std::endl;
    int N_calc = V_phot_out_rate.size();
    if (only_first_component) N_calc = 1;

    for (int i = 0; i < dat.nbins_pho; i++)
        for(int m = 0; m<V_phot_out_rate.size(); m++)
            V_phot_out_rate[m].get()[i] = 0.0;

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int i = 0; i < dat.nbins_pho; i++)
    {
        std::vector <double> y (N_calc, 0.0);

        for(int j=1; j<dat.nbins_lep-1; j++)
        {
            double z = KER_PsyU(i,j);

            for(int m=0; m<N_calc; m++)
            {
                y[m] += z * V_elec_in[m].get()[j];
            }
        }

        for(int m=0; m<N_calc; m++)
               V_phot_out_rate[m].get()[i] = dat.dlnE * y[m];
    }
}