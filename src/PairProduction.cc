#include "AM3/PairProduction.h"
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





Pair::Pair(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
{
    clear_internal_arrays();
    for (int i = 0; i < 2101; i++)
    {
        A0V[i] = A0f(-1.0 + 0.01 * i);
        A_A0_hV[i] = A_A0_hf(-1.0 + 0.01 * i);
    }
    // reinitialize_empty_kernels(true);
}

void Pair::clear_internal_arrays()
{
    epspairL = Eigen::VectorXd::Zero(dat.nbins_lep);
    afpairG = Eigen::VectorXd::Zero(dat.nbins_pho);
    PP_NG = Eigen::VectorXd::Zero(dat.nbins_pho);
}

void Pair::reinitialize_empty_kernels(bool feedback_8bin)
{
    // photon photon annihilation kernel
    KER_phibarD = std::make_shared<Eigen::MatrixXd>(
        Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_pho));
    // photon-photon to electron feedback kernel
    if(!feedback_8bin)
        KER_outerPP = std::make_shared<Eigen::VectorXi>(
            Eigen::VectorXi::Zero(dat.nbins_lep));
        KER_innerPP = std::make_shared<Eigen::MatrixXi>(
            Eigen::MatrixXi::Zero(dat.nbins_lep, dat.nbins_pho));
        KER_RggD1pair = std::make_shared<std::vector<Eigen::MatrixXd>>(
            dat.nbins_lep, Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_pho));
}

void Pair::initialize_kernels(bool photonLoss, bool feedback, bool feedback_8bin)
{
    if(photonLoss)
    {
        if(verbose)
            std::cout<<"computing photon to pair annihilation kernel"<<std::endl;
        // photon photon annihilation kernel
        for (int i = 0; i < dat.nbins_pho; i++)
            for (int j = 0; j < dat.nbins_pho; j++)
                (*KER_phibarD)(i,j) = (
                    0.375 * phibar(dat.egrid_pho[i], dat.egrid_pho[j]) 
                    / dat.egrid_pho[i] / dat.egrid_pho[i] 
                    / dat.egrid_pho[j] / dat.egrid_pho[j]);   
    }
    // pair production e sources
    if (feedback)
    {  // photon-photon to electron feedback kernel
        if (!feedback_8bin)
        {
            if(verbose)
                std::cout<<"computing full e+/- pair production kernel"<<std::endl;
            for(int i=0; i<dat.nbins_lep; i++)
            {
                (*KER_outerPP)(i) = outerPP(i);
                for(int j=0; j<dat.nbins_pho; j++)
                {
                    (*KER_innerPP)(i,j) = min(
                        innerPP(dat.egrid_pho[j], dat.egrid_lep[i]),
                        dat.nbins_pho - 1);
                    for(int k=0; k<dat.nbins_pho; k++){
                        (*KER_RggD1pair)[i](j,k) = RggD1(
                            dat.egrid_lep[i], dat.egrid_pho[j], dat.egrid_pho[k]);
                        
                    }
                }
            }
        }
        else 
            if(verbose)
                std::cout << "using eight-bin approx. for e+- distribution from pair production" << std::endl;
    }
}

void Pair::Calc_Pair_Phot()
{
    if(verbose)
        std::cout<<"computing pair annihilation photon losses"<<std::endl;

    Eigen::VectorXd photons = Eigen::Map<const Eigen::ArrayXd, Eigen::Unaligned>(
        dat.photons.data(), dat.photons.size());

    afpairG = dat.dlnE * ((*KER_phibarD) * photons);
}

double Pair::phibar(double a, double b)
{ //photon, photon.

    double x = a * b;

    if (x <= 1.0)
        return 0.0;

    else if (x > 1.0 && x <= 1.1)
        return phibar1(x);

    else if (x > 1.1 && x < 5.0)
        return phibar2(x, -1.0 + 2.0 * x * (1.0 + sqrt(1.0 - 1.0 / x)));

    else
        return phibar3(x);
}

double Pair::phibar1(double s)
{
    double s1 = s - 1.0;
    double s2 = s1 * sqrt(s1);
    // 3.614286 = 253/70;
    return s2 * (1.333333 + 1.2 * s1 - 253./70. * s1 * s1);

} 

double Pair::phibar2(double s, double w)
{

    double v = log(w);
    double u = 1.0 - 1.0 / s;

    return (2.0 - 4.0 * s) * sqrt(u) + v * (4.0 * log(1.0 + w) - 3.0 * v + s * (1.0 + u * u)) - 3.289868 + phisum(w);

} //3.289868 = pi*pi/3

double Pair::phibar3(double s)
{

    double w = log(4.0 * s);

    return (2.0 * s + w) * (w - 2.0) + (w + 1.125) / s - 0.289868;

} //1.125 = 9/8 ; 0.289868 = pi*pi/3-3

double Pair::phisum(double w)
{

    double k = 0.0;

    for (int i = 1; i < 15; i++)
        k += signf(i) / (pow(w, i) * i * i);

    return -4.0 * k;
}




// e source terms

void Pair::Calc_Pair_Lep(int max_com_energy_factor) // NO opt but + renormalization
{                          // OK
    if (verbose)
    {
        cout << " Calculate pair feedback full" << std::endl;
    }

    for (int i = 0; i < dat.nbins_lep; i++) epspairL(i) = 0.0;

    for (int i = 0; i < dat.nbins_pho; i++)
        PP_NG(i) = dat.photons[i] / dat.egrid_pho[i] / dat.egrid_pho[i];

    # pragma omp parallel for num_threads(N_PARALLEL_THREADS)
    for (int i = 1; i < dat.nbins_lep - 1; i++)
    {
        double x = 0.0;
        for (int j = (*KER_outerPP)(i); j < dat.nbins_pho; j++)
        {

            int kmax = min(
                -j + 2 * dat.ind_min_energy_pho + max_com_energy_factor,
                dat.nbins_pho
            ); 

            for (int k = (*KER_innerPP)(i,j); k < kmax; k++)

                x += (*KER_RggD1pair)[i](j,k) * PP_NG(k) * PP_NG(j);
        }
        epspairL(i) = x * dat.dlnE * dat.dlnE * 0.75 * dat.egrid_lep[i];
    }

    // + RENORMALIZE to total absorption rate of photon energy

    double r_alpha_phot = 0.0;

    for(int i=dat.ind_min_energy_pho; i<dat.nbins_pho; i++) {
        r_alpha_phot += dat.egrid_pho[i]*afpairG(i) * dat.photons[i];}

    double r_epspairl_raw = 0.0;

    for(int i=0; i<dat.nbins_lep; i++) r_epspairl_raw += dat.egrid_lep[i]*epspairL(i);

    if(r_epspairl_raw>1.0e-100)
        for(int i=0; i<dat.nbins_lep; i++) 
            epspairL(i) *= 0.5*r_alpha_phot/r_epspairl_raw;
    epspairL(0) = 0.0;
    // END of renormalization
}

// 7 bin approximation (requires afpair to be calculated)
void Pair::Calc_Pair_Lep_OPT()
{
    if(verbose){
		cout << " Calculate pair feedback 8bin" << std::endl;
	}

    for (int i = 0; i < dat.nbins_lep; i++) epspairL(i) = 0.0;

    // for (int i = 0; i < dat.nbins_pho; i++) PP_NG(i) = dat.photons[i] / dat.egrid_pho[i] / dat.egrid_pho[i];

    // eight bin treatment for redistributed pairs

    for(int j=dat.ind_min_energy_pho; j<dat.nbins_pho; j++)
    {
        if (j>dat.ind_min_energy_pho+13) // energy of photon > 4*mec^2
        {
            double N_phot = afpairG(j) * dat.photons[j];

            const double N_span = 8.0;
            int ind_mec2_half = j-dat.ind_min_energy_pho-7;
            int uniform_log_shift_neg[7] = {0, 1, 3, 4, 7, 10, 17}; //log(2.0-exp(i*0.1))/0.1;
            int uniform_log_shift_pos[8] = {0, 1, 2, 3, 4, 5, 6, 7};
            for (int w=0; w<8; w++)
            {
                int index_eplus = ind_mec2_half+uniform_log_shift_pos[w];
                if(index_eplus>=0 && index_eplus< dat.nbins_lep)
                    epspairL(index_eplus) += 0.5 * N_phot / N_span;
            }
            for (int w=0; w<7; w++)
            {
                int index_eminus = ind_mec2_half-uniform_log_shift_neg[w];
                if(index_eminus>=0 && index_eminus< dat.nbins_lep)
                    epspairL(index_eminus) += 0.5 * N_phot / N_span;
            }
        }
    }
    epspairL(0) = 0.0;
}

// Inner integration limit for R_gg
int Pair::innerPP(double x, double gm)
{

    if (x <= 0.5)
    {

        int q = (int)((log(gm - x + 0.5 * (Fpp_m(x, gm) + 1.0 / Fpp_m(x, gm))) / dat.dlnE + dat.ind_min_energy_pho + 1));

        return min(max(q, 0), dat.nbins_pho);
    }

    else if (x > 0.5 && x < 1.0 && gm < gmB(x))
    {

        int q = (int)((log(gm - x + 0.5 * (Fpp_m(x, gm) + 1.0 / Fpp_m(x, gm))) / dat.dlnE + dat.ind_min_energy_pho + 1));

        return min(max(q, 0), dat.nbins_pho);
    }

    else if (x > 1.0 && gm < gmB(x))
    {

        int q = (int)((log(gm - x + 0.5 * (Fpp_p(x, gm) + 1.0 / Fpp_p(x, gm))) / dat.dlnE + dat.ind_min_energy_pho + 1));

        return min(max(q, 0), dat.nbins_pho);
    }

    else
        return 0;
}

// Outer integration limit for R_gg
int Pair::outerPP(int i)
{

    int q = (int)((log(xL(dat.egrid_lep[i])) / dat.dlnE + dat.ind_min_energy_pho));

    return min(max(q, 0), dat.nbins_pho - 1);
}

double Pair::xL(double gm) { return 0.5 * gm * (1.0 - beta(gm, rp.REG)); }

double Pair::gmA(double x) { return (4.0 * x * x + 1.0) * 0.25 / x; }

double Pair::gmB(double x) { return x - (x - 1.0) / (2.0 * x - 1.0); }

double Pair::Fpp_m(double x, double gp) { return 2.0 * x - gp * (1.0 - beta(gp, rp.REG)); }

double Pair::Fpp_p(double x, double gp) { return 2.0 * x - gp * (1.0 + beta(gp, rp.REG)); }


// e source term kernel and functions for it
double Pair::RggD1(double gm, double x, double x1)
{

    double gp = x + x1 - gm;
    double KU, KL;

    if (gp > 10.0 && gm > 10.0)
    {
        KL = 0.25 / gp + 0.09375 / gp / gp / gp + 0.25 / gm + 0.09375 / gm / gm / gm;
        KU = 0.5 * (gp + sqrt(gp * gp - 1.0) + gm + sqrt(gm * gm - 1.0));
    }
    else if (gp > 10.0 && gm <= 10.0)
    {
        KL = 0.5 * (0.5 / gp + gm - sqrt(gm * gm - 1.0));
        KU = gp + 0.5 * (gm + sqrt(gm * gm - 1.0));
    }
    else if (gp <= 10.0 && gm > 10.0)
    {
        KL = 0.5 * (gp - sqrt(gp * gp - 1.0) + 0.5 / gm);
        KU = gm + 0.5 * (gp + sqrt(gp * gp - 1.0));
    }
    else
    {
        KL = 0.5 * (gp - sqrt(gp * gp - 1.0) + gm - sqrt(gm * gm - 1.0));
        KU = 0.5 * (gp + sqrt(gp * gp - 1.0) + gm + sqrt(gm * gm - 1.0));
    }

    if (gp <= 1.000 || gm <= 1.000)
        return 0.0;
    else if (x < KL || x1 < KL)
        return 0.0;
    else if (x > KU || x1 > KU)
        return 0.0;
    else
    {

        double

            T = x + x1,

            XUpper = XcmU(gm, x, x1),
            XLower = XcmL(gm, x, x1),

            u = 4.0 * XUpper * XUpper / T / T,
            v = 4.0 * XLower * XLower / T / T,

            h_NH_U = ((gm - x) * (gm - x) - 1.0) * XUpper * XUpper / (x * x1), // NH = normal hierachy, gm,x,x1,xcm
            h_NH_L = ((gm - x) * (gm - x) - 1.0) * XLower * XLower / (x * x1),

            h_IH_U = ((gm - x1) * (gm - x1) - 1.0) * XUpper * XUpper / (x * x1), // IH = inverted hierachy, gm,x1,x,xcm
            h_IH_L = ((gm - x1) * (gm - x1) - 1.0) * XLower * XLower / (x * x1),

            TD2A = TD2(gm, x, x1, XUpper),
            TD2B = TD2(gm, x, x1, XLower),
            TD2C = TD2(gm, x1, x, XUpper),
            TD2D = TD2(gm, x1, x, XLower);

        if (h_NH_U > 1000.0 && h_NH_L > 1000.0)
        {
            TD2A = -(XUpper * XUpper + 2.0 * log(XUpper)) / sqrt((gm - x) * (gm - x) - 1.0);
            TD2B = -(XLower * XLower + 2.0 * log(XLower)) / sqrt((gm - x) * (gm - x) - 1.0);
        }

        if (h_IH_U > 1000.0 && h_IH_L > 1000.0)
        {
            TD2C = -(XUpper * XUpper + 2.0 * log(XUpper)) / sqrt((gm - x1) * (gm - x1) - 1.0);
            TD2D = -(XLower * XLower + 2.0 * log(XLower)) / sqrt((gm - x1) * (gm - x1) - 1.0);
        }

        if (u < 0.01 && v < 0.01)
            return -0.25 * (0.5 * T * (u - v) + TD2A - TD2B + TD2C - TD2D);

        return -0.25 * (T * (sqrt(1.0 - v) - sqrt(1.0 - u + 1.0e-9)) + TD2A - TD2B + TD2C - TD2D);
    }

    //-0.25: The minus sign: to correct the order of integration limits. See Nagirner and
    //Loskutov 1999. The integration from mu(L) to mu(U) corresponds to omega or Xcm (U) to (L).
}


double Pair::XcmU(double gm, double x, double x1)
{

    double gp = x + x1 - gm;

    if (gp > 15.0 && gm > 15.0)
        return min(sqrt(x * x1), sqrt(gp * gm));

    else
        return min(sqrt(x * x1), sqrt(0.5 * (gm * gp + 1.0 + sqrt(gm * gm - 1.0) * sqrt(gp * gp - 1.0))));
}

double Pair::XcmL(double gm, double x, double x1)
{

    double gp = x + x1 - gm; //Pay special Attention: Cancellation between large terms occurs.

    if (gp > 10.0)
    {
        if (gm > 10.0)
            return 0.5 * sqrt(2.0 + gp / gm + gm / gp);
        //0.5 * sqrt(2.0+gp/gm+gm/gp-1.0/gp/gm+0.25*gp/gm/gm/gm+0.25*gm/gp/gp/gp);
        else if (gm < 1.001)
            return 1.001;
        else
            return sqrt(0.5 * ((gm - sqrt(gm * gm - 1.0 + rp.REG)) * (gp - 0.5 / gp) + 1.0));
    }
    else if (gp < 1.001)
        return 1.001;
    else
    {
        if (gm > 10.0)
            return sqrt(0.5 * ((gp - sqrt(gp * gp - 1.0 + rp.REG)) * (gm - 0.5 / gm) + 1.0));
        else if (gm < 1.001)
            return 1.001;
        else
            return sqrt(0.5 * (gp * gm + 1.0 - sqrt((gp * gp - 1.0) * (gm * gm - 1.0))));
    }
}

double Pair::TD2(double gm, double x, double x1, double xcm)
{

    //because TD2 only appears in Rgg_D1, the boundary checks for those
    //variables are not performed repetitively.

    double y = sqrt(x * x1);
    double y2 = y * y;
    double q = xcm / y;
    double h = ((gm - x) * (gm - x) - 1.0) * q * q;

    if (h > 1000.0)
        return -(xcm * xcm + h / (xcm * xcm) +
                 0.886294 - 0.5 * (gm * (x1 - x) + x * x) / y2 + log(h)) *
               q / sqrt(h);

    else if (h < -0.999) //see "SSC_pair.nb" for addional information. ; h+1.0<0.001
        return q * (q * q * (y2 - 1.0) * (-1.5707963) + 0.5 * ((x1 - x) / y2 - 6.28319));

    else
    {
        double Ah = sqrt(1.0 + h);

        return q * q * q * (y2 - 1.0) * A_A0_h(h) - Ah / (xcm * y) +
               0.5 * q * ((1.0 + (gm * (x1 - x) + x * x) / y2 - 2.0 * q * q) / Ah - 4.0 * A0(h));
    }
}
double Pair::A_A0_h(double h)
{ //a prescription to numerical cancellations.

    if (h <= 20.0)
    {
        int i = 100 + (int)(h / 0.01);
        return A_A0_hV[i];
    }

    else
        return -(1.0 - (0.693147 + 0.5 * log(h)) / h) / sqrt(h);
}

double Pair::A0(double h)
{

    if (h < 20.0)
    {
        int i = 100 + (int)(h / 0.01);
        return A0V[i];
    }
    else
        return (0.693147 + 0.5 * log(h)) / sqrt(h);
}

double Pair::A0f(double h)
{

    if (h > 1.0e-6)
        return log(sqrt(h) + sqrt(1.0 + h)) / sqrt(h);

    else if (h < -1.0e-6)
        return asin(sqrt(-h) - 1.0e-8) / sqrt(-h);

    else
        return 1.0 - h / 6.0;
}


double Pair::A_A0_hf(double h)
{ //a prescription to numerical cancellations.//0.107143=3/28;

    if (h >= -0.1 && h <= 0.1)
        return -0.666667 + (0.2 - (0.107143 - 0.0694444 * h) * h) * h;

    else
        return (A0f(h) - sqrt(1.0 + h + 1.0e-8)) / h;
}
