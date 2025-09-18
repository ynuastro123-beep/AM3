#include "AM3/BetheHeitler.h"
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




BetheHeitler::BetheHeitler(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    // reinitialize_empty_kernels(1, 1, 0, dat.nbins_pho_hadgrid);
}

void BetheHeitler::clear_internal_arrays()
{
    QBH_LGen = Eigen::VectorXd::Zero(dat.nbins_lep);
    ABHHadP = Eigen::VectorXd::Zero(dat.nbins_had);
	vec_of_res_bh_opt.resize(dat.nbins_lep, Eigen::VectorXf::Zero(dat.nbins_had));

}
void BetheHeitler::reinitialize_empty_kernels(
    int rad_fast, int n_el_out, int proton_in_min, int photon_in_max)
{
    int _n_el_out = 1;
    int _proton_in_min = 0;
    int _photon_in_max = dat.nbins_pho;

    if(rad_fast)
    {   // use optimized BH kernel
        _n_el_out = n_el_out;
        _proton_in_min = proton_in_min;
        _photon_in_max = photon_in_max;
    }
    update_dim_KERBH(dat.nbins_lep/_n_el_out, dat.nbins_had-_proton_in_min, _photon_in_max);

    // proton loss term
    KER_BH_LOSS = std::make_shared<Eigen::MatrixXd>(
        Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_pho)
    );
}

void BetheHeitler::update_dim_KERBH(int e_out_dim, int proton_in_dim, int photon_in_dim) {
    voM_KER_BH_LGen = std::make_shared<std::vector<Eigen::MatrixXf>>(
        e_out_dim, Eigen::MatrixXf::Zero(proton_in_dim, photon_in_dim));
    //   cout << "set KERBH dims to: e out " << e_out_dim << ", p in " << dat.nbins_had << ", ph in " << photon_in_dim << std::endl;
}

void BetheHeitler::initialize_kernels(
    int rad, int cool, int rad_fast, int n_el_out, int proton_in_min, int photon_in_max)
{
    if (rad)
    {
        if(verbose)
            std::cout<<"computing BH e+/- generation kernel. Using "
                "n_el_out: " << n_el_out << ", proton_in_min: " 
                << proton_in_min << ", photon_in_max: " 
                << photon_in_max <<std::endl;

        # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
        for(int i=0;i<dat.nbins_lep;i+=n_el_out){
            // if((i<dat.nbins_lep)){
            //     cout << "i:" << i << " " << dat.nbins_lep << std::endl;
            // }
            for(int j=proton_in_min;j<dat.nbins_had;j++)
                for(int k=0;k<photon_in_max;k++)
                    if((i<dat.nbins_lep)&&(j<dat.nbins_had)&&(k<photon_in_max)&&(k<dat.nbins_pho_hadgrid)){
                        // cout << "i:" << i << "j:" << j << "k:" << k << std::endl;
                        (*voM_KER_BH_LGen)[i/n_el_out](j-proton_in_min,k) = (float)(
                            bh_kernal_elec_gen(
                                dat.egrid_had_leptons[i]/masse, 
                                dat.egrid_had[j]/massp, 
                                dat.egrid_had_photons[k]/masse));
                    }
        }       
    }
    if(cool)
    {// proton loss term
        
        if(verbose)
            std::cout<<"computing BH proton loss kernel"<<std::endl;

        for(int i=0; i<dat.nbins_had; i++)
            for(int j=0; j<dat.nbins_pho; j++)
                (*KER_BH_LOSS)(i,j) = bh_kernal_proton_loss(
                    dat.egrid_had[i]/massp, dat.egrid_had_photons[j]/masse);
    }
    
}


// Bethe-Heitler: NOTE: We neglect the proton recoil. (Following Aharonian 2008) 
// --> we are overshooting the cutoff energy a bit 
// For produciton of pairs, all included in that Aharonian
// For cooling rate: Dermer Menon 2009 (it's a continuous loss)

// every nelout-th grid point for e+/-, proton grid above prinmin
// photon grid up to phinmax
void BetheHeitler::Calc_BH_Rad(int nelout, int prinmin, int phinmax)
{
    if (verbose)
    {
        cout << " computing BH radiation term" << std::endl;
    }
    for (int i = 0; i < dat.nbins_lep; i++) QBH_LGen(i) = 0.0;

    const double k_inj_rate = c0*3.0/(16.0*mathpi) * sigmaT / 137.0;

    const double EigenHa = 1.0; 

    double EigenRN = 1.0e-50; // renormalize vector v_phot to ensure that the values can be covered by "float".

    for (int k=0; k < phinmax; k++) EigenRN += dat.photons_on_had_grid[k];

    Eigen::VectorXf v_phot(phinmax);

    for(int k=0; k<phinmax; k++) v_phot(k) = (float)(dat.photons_on_had_grid[k]/EigenRN);

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int i = 0; i < dat.nbins_lep/nelout; i+=nelout)
    {
        double x = 0.0;
        // cout << "before matrix prod." << i << std::endl;
        // cout << dat.voM_KER_BH_LGen[i].rows() << " x " << dat.voM_KER_BH_LGen[i].cols() << ", " << v_phot.size()<< std::endl;
        vec_of_res_bh_opt[i] = (*voM_KER_BH_LGen)[i] * v_phot; // Eigen matrix dot product

        for (int j = prinmin; j < dat.nbins_had; j++)
        {
            x += vec_of_res_bh_opt[i](j-prinmin) * dat.protons[j];
        }

        QBH_LGen(i) = EigenHa * EigenRN * x * dat.dlnE * dat.dlnE * k_inj_rate;
    }
    if (nelout==2) // interpolate
    {
        for (int i = 0; i < dat.nbins_lep/2-2; i++)
        {
            QBH_LGen(2*i+1) = exp(0.5*(log(QBH_LGen(2*i))+log(QBH_LGen(2*i+2))));
        }
    }
}

void BetheHeitler::Calc_BH_Cool()
{
    if(verbose)
        std::cout<<"computing BH proton cooling term"<<std::endl;
            
    for (int i = 0; i < dat.nbins_had; i++) ABHHadP(i) = 0.0;

    const double k_rate_semiana = (3.0/8.0/mathpi)*(1.0/137.0)*sigmaT*c0*(masse/massp);
    for(int j=0; j<dat.nbins_had; j++)
    {
        double rj = 0.0;
        double gp = dat.egrid_had[j]/massp;

        for(int i=0; i<dat.nbins_pho; i++)
        {
            double Eph=dat.egrid_had_photons[i]/masse;
            if (Eph<1.0/gp) continue;
            else 
                rj += (*KER_BH_LOSS)(j,i) * dat.photons_on_had_grid[i]; //bh_eloss_kernal_semiana(gp,Eph)
        }
        ABHHadP(j) = -rj * k_rate_semiana * dat.dlnE; // gamma_p dot = cooling.

    }
}


double BetheHeitler::bh_kernal_elec_gen(double Ee, double gp, double Eph)
// returns a EdN/dE/dt spectrum in the unit of per cm^3 per s
{
    double upper = 2.0*gp*Eph;
    double lower = (gp+Ee)*(gp+Ee)/(2.0*gp*Ee);

    double diff=(upper-lower)/lower;
    double tolerance = 1.0e-8;
    double y=0.0;

    if(diff<tolerance); // integration over photon can be performed on the entire grid as it auto-skips below-threshold photons
    else
    {
        y = RK4_3(outer,lower,upper,gp,Ee,5)*Ee/2.0/gp/gp/gp/Eph/Eph;
    }

    return y;
}

double BetheHeitler::outer(double gp, double Ee, double omega)
{

    double REG = 1.0e-5;

    double lower = (gp*gp+Ee*Ee)/(2.0*gp*Ee)+REG;
    double upper = omega-1.0-REG;
    double diff = (upper-lower)/lower;

    double tolerance = 1.0e-4;

    double y=0.0;

    if(diff<-tolerance)
    {
        cout << "gp = " << gp << "\n";
        cout << "Ee = " << Ee << "\n";
        cout << "om = " << omega << "\n";
        cout << "lo = " << lower << "\n";
        cout << "up = " << upper << "\n";
        string err_msg = "in function BetheHeitler::outer, upper/lower - 1 > tolerance\n";
        throw std::invalid_argument(err_msg);
    }
    else if( -tolerance<diff and diff<tolerance )
        ;
    else
    {
        y = RK4_4(inner,lower,upper,gp,Ee,omega,5); // here in RK4_4 integration method, 5 bins are enough
    }
    return y;
}

double BetheHeitler::inner(double gp, double Ee, double omega, double E_)
{
    double REG = 1.0e-20;
    double p_ = sqrt(E_*E_-1.0+REG);
    double ksi = (gp*E_-Ee)/(gp*p_);

    double y=0.0;

    if(ksi<-1.0 or ksi>1.0 or E_<1.0 or E_>omega-1.0)
    {
        y=0.0;
    }

    else
    {
        y=omega*sigma_W(omega,E_,ksi)/p_;
    }

    return y;
}

double BetheHeitler::sigma_W(double omega, double E_, double ksi)
// differential cross section = ddsigma/dg/du in Blumenethal 1970
// = the W function (eqn 62) in Kelner & Aharonian PRD 78, 034013 (2008)
// k = omega = photon E, g = E_ = electron E, ksi = u = cos(theta)
// all quantities in particle rest frame, in unit of electron rest mass
// unit : 3/(16 pi) * sigma_T * alpha_fine
{
    if (omega<2.0001 or omega>600.0) return 0.0;

    else
    {
        double REG = 1.0e-30;

        double k = omega;
        double g = E_;
        double u = ksi; // different notations in Blumenthal vs Kelner

        double p = sqrt(g*g-1.0+REG);
        double g1 = k - g;
        double p1 = sqrt(g1*g1-1.0+REG);
        double D = g - u * p;
        double T = sqrt(k*k+p*p-2.0*k*p*u);
        double d1T = log((T+p1)/(T-p1));
        double y1 = log((g1+p1)/(g1-p1))/p1;
        double Y = 2.0*log((g*g1+p*p1+1.0)/k)/(p*p);

        double A0 = p*p1/(k*k*k);
        double A1 = -4.0*(1.0-u*u)*(2.0*g*g+1.0)/(p*p*D*D*D*D);
        double A2 = (5.0*g*g-2.0*g*g1+3.0)/(p*p*D*D);
        double A3 = (p*p-k*k)/(T*T*D*D);
        double A4 = 2.0*g1/(p*p*D);
        double A50 = Y/(p*p1);
        double A51 = 2.0*g*(1.0-u*u)*(3.0*k+p*p*g1)/(D*D*D*D);
        double A52 = (2.0*g*g*(g*g+g1*g1)-7.0*g*g-3.0*g*g1-g1*g1+1.0)/D/D;
        double A53 = k*(g*g-g*g1-1.0)/D;
        double A6 = -(d1T/p1/T)*(2.0/D/D-3.0*k/D-k*(p*p-k*k)/T/T/D);
        double A7 = -2.0*y1/D;

        return A0*(A1+A2+A3+A4+A50*(A51+A52+A53)+A6+A7);
    }
}

double BetheHeitler::RK4_4( // integration method, over last var of function ff, with other three fixed
    double (*ff)(double,double,double,double),
    double lower, double upper, // lower limit, upper limit
    double var0, double var1, double var2,// first , second and third var values (fixed)
    const int N_BINS)
{
    const double DX = (upper-lower)/N_BINS;

    double x = lower;
    double y = 0.0;

    for(int i = 0; i<N_BINS; i++){

        double k1 = DX * ff(var0, var1, var2, x);
        double k2 = DX * ff(var0, var1, var2, x+0.5*DX);
        double k4 = DX * ff(var0, var1, var2, x+DX);
        y +=  (1.0/6.0)*(k1+k4) + (2.0/3.0)*k2;
        x += DX;
    }
    return y;
}

double BetheHeitler::RK4_3( // integration over last var, with other two fixed
    double (*ff)(double,double,double),
    double lower, double upper, // lower limit, upper limit
    double var0, double var1, // first , second var values (fixed)
    const int N_BINS)
{
    const double DX = (upper-lower)/N_BINS;

    double x = lower;
    double y = 0.0;

    for(int i = 0; i<N_BINS; i++){

        double k1 = DX * ff(var0, var1, x);
        double k2 = DX * ff(var0, var1, x+0.5*DX);
        double k4 = DX * ff(var0, var1, x+DX);
        y +=  (1.0/6.0)*(k1+k4) + (2.0/3.0)*k2;
        x += DX;
    }
    return y;
}

// proton losses below
// kernel
double BetheHeitler::bh_kernal_proton_loss(double gp, double Eph)
{
    return 0.5*bh_eloss_kernal_semiana_phi(2.0*gp*Eph)/gp/gp/Eph/Eph;
}

double BetheHeitler::bh_eloss_kernal_semiana_phi(double x)
{
// ref: Dermer and Menon Book 2009, Radiation from blackholes, eqn 9.36
    double y=0.0;

    if(x<2.0+1.0e-6);
    else if(x<25.0)
    {
        double z = x-2.0;
        y=(3.1416/12.0)*z*z*z*z/(1.0+0.8048*z+0.1459*z*z
            +1.137e-3*z*z*z-3.879e-6*z*z*z*z);
    }
    else
    {
        double z = log(x);
        y=x*( -86.07 + 50.96*z -14.45*z*z +8.0/3.0*z*z*z )
            /(1.0-2.910/x-78.35/x/x-1837.0/x/x/x);
    }
    return y;
}
