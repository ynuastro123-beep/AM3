#include "AM3/ProtonProton.h"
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

int getIndexBelow(std::vector<double> arr, int n, double target)
{
	if (target <= arr[0])
		return 0;
	if (target >= arr[n - 1])
		return n - 1;

  	int count = 1; 

  	while(arr[count] < target){
  		count ++; 
  	}
  	return count;
}

// below: array is defined on old grid, n is length of old grid
double InterpolateOnNewGrid(std::vector<double> oldgrid, std::vector<double> arr, int n, double new_position) {
	int idx_below = getIndexBelow(oldgrid	, n, new_position); 
	// linear extrapolation at the maximum grid
	if(idx_below == n-1){
		idx_below = n-2;
	}
	double new_val = arr[idx_below] + ((arr[idx_below+1] - arr[idx_below])/ (oldgrid[idx_below+1] - oldgrid[idx_below]))*(new_position - oldgrid[idx_below]);
	return new_val;
}





ProtonProton::ProtonProton(RunParams &rp, AM3Arrays &dat, bool verbose) 
    : rp(rp), dat(dat), verbose(verbose)
// ProtonProton: Handles P-P interactions
{
	E_trans = 100.0; // GeV
	K_pi = 0.112478; 

	Tp_th = 2.0*masspi0 + (masspi0*masspi0)/(2.0*massp);  // in GeV


	// set internal stuff to zero 
	reinitialize_empty_kernels(); 
	clear_internal_arrays();


	// for delta approximation
	egrid_shifted = Eigen::VectorXd::Zero(dat.nbins_had);
	for (int i = 0; i <dat.nbins_had; i++){
		egrid_shifted(i) = dat.egrid_had[i]/K_pi + massp;
	}

}

void ProtonProton::clear_internal_arrays()
{
	qpi0 = Eigen::VectorXd::Zero(dat.nbins_had);
	qpip = Eigen::VectorXd::Zero(dat.nbins_had);
	qpim = Eigen::VectorXd::Zero(dat.nbins_had);
	APP_PRO = Eigen::VectorXd::Zero(dat.nbins_had);
	epsilon_gamma_p2pi02GG = Eigen::VectorXd::Zero(dat.nbins_had);
}


void ProtonProton::reinitialize_empty_kernels()
{
	sigma_inel_pipm = Eigen::VectorXd::Zero(dat.nbins_had);
	sigma_inel_pi0 = Eigen::VectorXd::Zero(dat.nbins_had);
	sigma_inel_pipm_shifted = Eigen::VectorXd::Zero(dat.nbins_had);
	sigma_inel_pi0_shifted = Eigen::VectorXd::Zero(dat.nbins_had);
	kappa_prot_pipm = Eigen::VectorXd::Zero(dat.nbins_had);
	kappa_prot_pi0 = Eigen::VectorXd::Zero(dat.nbins_had);

	F_pipm = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);
	F_pi0 = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);
	KER_PP2Pipm = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);
	KER_PP2Pi0 = Eigen::MatrixXd::Zero(dat.nbins_had, dat.nbins_had);

	KER_FP2Pi02GG = Eigen::MatrixXd::Zero(dat.nbins_pho, dat.nbins_had);

}

// Function used for pre-computing arrays at initialisation of the module
void ProtonProton::initialize_kernels(
	bool pi0_into_cascade, double EtransGeV, int pp_model_charged_pions, int pp_model_neutral_pions)
{
	if(EtransGeV<0) 
	{
		cout<<"transition energy [GeV] for pp delta approx. is set to a value below 0! EtransGeV = " 
		<< EtransGeV << ". Using 100 GeV instead." << std::endl;
		E_trans = 100;
	}
	else
	{
		E_trans = EtransGeV;
	}
	if((pp_model_charged_pions>=0)&&(pp_model_charged_pions<=1))
	{
		pp_model_charged_pions = pp_model_charged_pions;
	}
	else
	{
		cout<<"cascade for pp can be either 0 or 1! pp_model_charged_pions = " 
		<< pp_model_charged_pions << ". Using 0=SIBYLL instead." << std::endl;
		pp_model_charged_pions = 0;
	}
	if((pp_model_neutral_pions>=0)&&(pp_model_neutral_pions<=3))
	{
		pp_model_neutral_pions = pp_model_neutral_pions;
	}
	else
	{
		cout<<"cascade for pp can be either 0, 1, 2 or 3! pp_model_neutral_pions = " 
		<< pp_model_neutral_pions << ". Using 0=SIBYLL instead." << std::endl;
		pp_model_neutral_pions = 0;
	}
	
	
	// pre-calculate ielastic cross section
	// Formula 1 of Kafexhiu ++ 2014 -- updated cross section
	for (int i = 0; i < dat.nbins_had; i++)
	{
		sigma_inel_pipm(i) = sigma_inel_Kafexhiu(dat.egrid_had[i], masspip);
		sigma_inel_pi0(i) = sigma_inel_Kafexhiu(dat.egrid_had[i], masspi0);
	}
	/*
	// Formula 79 of Kelner et al. 2006

	double E_th_pi0 = 2 * masspi0 + massp + masspi0*masspi0/(2*massp);
	double E_th_pipm = 2 * masspip + massp + masspip*masspip/(2*massp);

	for (int i = 0; i < dat.nbins_had; i++){
		double L = log(0.001 * dat.egrid_had[i]);
		if (dat.egrid_had[i] > E_th_pi0)
			sigma_inel_pi0(i) = (34.3 + 1.88*L + 0.25 *L*L)*(1- pow((E_th_pi0/dat.egrid_had[i]),4))*(1- pow((E_th_pi0/dat.egrid_had[i]),4))*1.e-27; // cm-2
		if (dat.egrid_had[i] > E_th_pipm)
			sigma_inel_pipm(i) = (34.3 + 1.88*L + 0.25 *L*L)*(1- pow((E_th_pipm/dat.egrid_had[i]), 4))*(1- pow((E_th_pipm/dat.egrid_had[i]), 4))*1.e-27; // cm-2
	}
	*/
	


	// pre-calculate redistribution function

    if(verbose)
        std::cout<<"computing proton proton emission kernel"<<std::endl;
	//loop over proton array
	for (int j = 0; j < dat.nbins_had; j++)
	{
		// loop over full pion array
		if(dat.egrid_had[j] > E_trans / 5) // some overlap towards lower energies (factor 5)
		{
			for (int i = 0; i < dat.nbins_had; i++)
			{
				if(dat.egrid_had[i] < dat.egrid_had[j] ) // E_pi < E_p
				{
					// parameterisation
					if(pp_model_charged_pions==0)
					{
						// ----------- SIBYLL --------------
						// Formula 12 of Kelner et al. 2006
						double L = log(0.001 * dat.egrid_had[j] );
						double a = 3.67 + 0.83 *L + 0.075 * L*L;
						double B = a + 0.25;
						double r = 2.6 /sqrt(a);
						double alpha = 0.98 / sqrt(a);
						double x = dat.egrid_had[i]/dat.egrid_had[j];
						double xtoalphaminusone = pow(x, (alpha-1)); 
						double xtoalpha = pow(x, alpha);
						double to_exponate = (1-xtoalpha)/(1+r*xtoalpha*(1-xtoalpha));
						double F_over_cutoff = 4 * alpha * B * xtoalphaminusone *pow(to_exponate,4) * 
											(1/(1-xtoalpha)+ r*(1- 2*xtoalpha)/(1+r*xtoalpha*(1-xtoalpha)));

						if (dat.egrid_had[i] > masspi0)
						{
							double cutoff = sqrt(1 - masspi0/(dat.egrid_had[i]));
							F_pi0(i,j) = F_over_cutoff * cutoff; 
							KER_PP2Pi0(i,j) = F_over_cutoff * cutoff * dat.egrid_had[i]/dat.egrid_had[j] * c0 * sigma_inel_pi0(j);
						}
						if (dat.egrid_had[i] > masspip){
							double cutoff = sqrt(1 - masspip/(dat.egrid_had[i]));
							F_pipm(i,j) = F_over_cutoff * cutoff; 
							KER_PP2Pipm(i,j) = F_over_cutoff * cutoff * dat.egrid_had[i]/dat.egrid_had[j] * c0 * sigma_inel_pipm(j);
						}

					}// parameterisation
					else if(pp_model_charged_pions==1)
					{
						// ----------- QGSJET --------------
						// Formula 6 of Kelner et al. 2006
						double L = log(0.001 * dat.egrid_had[j] );
						double B = 5.58 + 0.78 *L + 0.1 * L*L;
						
						double r = 3.1 /pow(B, 1.5);
						double alpha = 0.89 / sqrt(B) / (1-exp(-0.33*B));
						double x = dat.egrid_had[i]/dat.egrid_had[j];
						double xtoalphaminusone = pow(x, (alpha-1)); 
						double xtoalpha = pow(x, alpha);
						double to_exponate = (1-xtoalpha)/pow(1+r*xtoalpha, 3);
						double F_over_cutoff = 4 * alpha * B * xtoalphaminusone *pow(to_exponate,4) * 
											(1/(1-xtoalpha)+ 3*r/(1+r*xtoalpha));

						if (dat.egrid_had[i] > masspi0)
						{
							double cutoff = sqrt(1 - masspi0/(dat.egrid_had[i]));
							F_pi0(i,j) = F_over_cutoff * cutoff; //*dat.egrid_had[i]/dat.egrid_had[j] ;
							KER_PP2Pi0(i,j) = F_over_cutoff * cutoff * dat.egrid_had[i]/dat.egrid_had[j] * c0 * sigma_inel_pi0(j);
						}
						if (dat.egrid_had[i] > masspip){
							double cutoff = sqrt(1 - masspip/(dat.egrid_had[i]));
							F_pipm(i,j) = F_over_cutoff * cutoff; //*dat.egrid_had[i]/dat.egrid_had[j]; 
							KER_PP2Pipm(i,j) = F_over_cutoff * cutoff * dat.egrid_had[i]/dat.egrid_had[j] * c0 * sigma_inel_pipm(j);
						}
					}
				}
			}
		}
	}


	// pre-calculate multiplicities
    if(verbose)
        std::cout<<"computing proton proton multiplicites"<<std::endl;
	for (int j = 0; j < dat.nbins_had; j++) // loop over pion array
	{
		if(dat.egrid_had[j] >= E_trans)
		{
			double Ekin = dat.egrid_had[j] - massp; 
			// integrate with trapeziodal rule
			for (int i = 1; i < j; i++)
			{
				// notation in Kelner et al. unclear (integral in dx, not dE_pi)
				// kappa = 1/Ekin * int dE_pi * E_pi * F_pi/ E_p
				kappa_prot_pi0(j) += dat.dlnE * F_pi0(i,j) * dat.egrid_had[i]*dat.egrid_had[i] / dat.egrid_had[j]/ Ekin;
				kappa_prot_pipm(j) += dat.dlnE * F_pipm(i,j) * dat.egrid_had[i]*dat.egrid_had[i] / dat.egrid_had[j]/ Ekin;
			}
		}
	}

	// pre-calculate delta distribution arrays
    if(verbose)
        std::cout<<"computing proton proton delta-approx. kernels"<<std::endl;
	int idx_etrans;
	idx_etrans = getIndexBelow(dat.egrid_had, dat.nbins_had, E_trans)+1;
	K_pi = kappa_prot_pi0[idx_etrans];
	// std::cout << "pion multiplicity: " << K_pi << std::endl;
	//loop over proton array
	// Below 100 GeV: delta function approximation with kappa = same as at transition energy

	for (int j = 0; j < dat.nbins_had; j++)
	{
		if(dat.egrid_had[j] < E_trans){
			kappa_prot_pipm(j) = K_pi; 
			kappa_prot_pi0(j) = K_pi; 
		}
	}

	for (int i = 0; i <dat.nbins_had; i++)
	{
		// shifted energy grid for delta approximation
		egrid_shifted(i) = dat.egrid_had[i]/K_pi + massp;
		sigma_inel_pipm_shifted(i) = sigma_inel_Kafexhiu(egrid_shifted(i), masspip);
		sigma_inel_pi0_shifted(i) = sigma_inel_Kafexhiu(egrid_shifted(i), masspi0);
	}

	// pre-calculate combined pp->pi0->gamma kernel from Kafexhiu et al. 2014
	
    if(verbose)
        std::cout<<"computing proton proton direct pp->pi0->gamma kernel"<<std::endl;
	// if (!pi0_into_cascade){ // commented out to switch while using
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		for (int j = 0; j < dat.nbins_had; j++)
		{
			// double r = dat.egrid_hadPh[i] / dat.egrid_had[j];
			if(pp_model_neutral_pions==0)
			{
				// SIBYLL
				KER_FP2Pi02GG(i,j) = dat.dlnE * dat.egrid_had_photons[i] * dsigma_dEgamma_SIBYLL(dat.egrid_had[j], dat.egrid_had_photons[i]) * c0;
			}
			if(pp_model_neutral_pions==1)
			{
				// QGSJET
				KER_FP2Pi02GG(i,j) = dat.dlnE * dat.egrid_had_photons[i] * dsigma_dEgamma_QGSJET(dat.egrid_had[j], dat.egrid_had_photons[i]) * c0;
			}
			if(pp_model_neutral_pions==2)
			{
				// Geant4
				KER_FP2Pi02GG(i,j) = dat.dlnE * dat.egrid_had_photons[i] * dsigma_dEgamma_Geant4(dat.egrid_had[j], dat.egrid_had_photons[i]) * c0;
			}
			if(pp_model_neutral_pions==3)
			{
				// Pythia8
				KER_FP2Pi02GG(i,j) = dat.dlnE * dat.egrid_had_photons[i] * dsigma_dEgamma_Pythia(dat.egrid_had[j], dat.egrid_had_photons[i]) * c0;
			}
		}
	}
	// }
}


double ProtonProton::sigma_inel_Kafexhiu(double Eproton, double mpi)
{
	double T_th = 2 * mpi + mpi*mpi/(2*massp);
	double T_p = Eproton - massp;
	double L = log(T_p/T_th); 
	double cutoff = pow((T_th/T_p), 1.9); 
	double mb2cm = 1e-27;
	if (T_p > T_th)
		return (30.7 - 0.96 *L + 0.18 *L*L)*pow((1- cutoff), 3)*mb2cm; // cm^2
	else
		return 0.0;
}


void ProtonProton::Calc_PP_ProtonLoss()
{
    if(verbose)
            std::cout<<"computing proton-proton proton-cooling term"<<std::endl;
    // cooling term for protons
	APP_PRO = -rp.pp_target_proton_density*c0*(
		// 2x charged pions, 1x neutral pions
		2 * kappa_prot_pipm.cwiseProduct(sigma_inel_pipm) + 
		kappa_prot_pi0.cwiseProduct(sigma_inel_pi0)
	);
}

void ProtonProton::Calc_PP_PionSrc(bool pi0_into_cascade)
{
    if(verbose)
            std::cout<<"computing proton-proton pion-generation term"<<std::endl;
	// int j_trans = (int)(log(E_trans)/dat.dlnE); // proton energy
	int i_trans = (int)(log(E_trans*K_pi)/dat.dlnE); // corresponding pion energy

	// loop over pion array
	for (int i = 0; i < dat.nbins_had; i++){
		qpip(i) = qpim(i) = qpi0(i) =0;
	}

	// delta treatment below E_trans
	for (int i = 0; i < i_trans; i++)// loop over pion array
	{	
		// egrid_shifted = Epi / kappa + m_p c^2
		// proton dn/dE at Epi/kappa 
		double N_P_shifted = InterpolateOnNewGrid(
			dat.egrid_had, dat.protons, dat.nbins_had, egrid_shifted(i)) / egrid_shifted(i); 
		qpip(i) += N_P_shifted*sigma_inel_pipm_shifted(i)*rp.pp_target_proton_density*c0*dat.egrid_had[i]/K_pi;
		qpim(i) += N_P_shifted*sigma_inel_pipm_shifted(i)*rp.pp_target_proton_density*c0*dat.egrid_had[i]/K_pi;
		if(pi0_into_cascade)
		{
			qpi0(i) += N_P_shifted*sigma_inel_pi0_shifted(i)*rp.pp_target_proton_density*c0*dat.egrid_had[i]/K_pi;
		}
	}
	
	// loop over pion array
	for (int i = i_trans; i < dat.nbins_had; i++){

		// loop over proton array above E_trans
		for (int j = 0; j < dat.nbins_had; j++){
			qpip(i)+= dat.dlnE * dat.protons[j] * rp.pp_target_proton_density * KER_PP2Pipm(i,j);
			qpim(i)+= dat.dlnE * dat.protons[j] * rp.pp_target_proton_density * KER_PP2Pipm(i,j);
			if(pi0_into_cascade)
			{
				qpi0(i)+= dat.dlnE * dat.protons[j] * rp.pp_target_proton_density * KER_PP2Pi0(i,j);
			}
		}
	}
}




void ProtonProton::Calc_PP_P2Pi02GG()
{
    if(verbose)
            std::cout<<"computing proton-proton direct pi0->gamma+gamma term"<<std::endl;

	Eigen::VectorXd protons = Eigen::Map<Eigen::VectorXd, Eigen::Unaligned>(
		dat.protons.data(), dat.protons.size());
	for (int j = 0; j < 3; j++){ protons[j] = 0.;}

	epsilon_gamma_p2pi02GG = Eigen::VectorXd::Zero(dat.nbins_pho);

	epsilon_gamma_p2pi02GG = KER_FP2Pi02GG * (protons * rp.pp_target_proton_density);
	
}


/**
 * Calculate the differential cross section for pp->pi0->gamma-ray.
 *
 * This function calculates the pp->pi0->gamma-ray differential cross section
 * function. It includes experimental data for Tp < 1 GeV,
 * Geant4 for 1 <= Tp <= 100 GeV and SIBYLL for Tp > 100 GeV
 *
 * @param Eproton - Proton energy in the LAB frame in [GeV]
 * @param Egamma - Energy of the gamma-ray in [GeV]
 * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
 */
double ProtonProton::dsigma_dEgamma_SIBYLL(double Eproton, double Egamma)
{
	double mb2cm = mubarn * 1e3;
	double Tp = Eproton - massp;
	return mb2cm * Amax_SIBYLL(Tp) * F_SIBYLL(Tp, Egamma);
}
/**
 * Calculate the differential cross section for pp->pi0->gamma-ray.
 *
 * This function calculates the pp->pi0->gamma-ray differential cross section
 * function. It includes experimental data for Tp < 1 GeV,
 * Geant4 for 1 <= Tp <= 100 GeV and QGSJET for Tp > 100 GeV
 *
 * @param Eproton - Proton energy in the LAB frame in [GeV]
 * @param Egamma - Energy of the gamma-ray in [GeV]
 * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
 */
double ProtonProton::dsigma_dEgamma_QGSJET(double Eproton, double Egamma)
{
	double mb2cm = mubarn * 1e3;
	double Tp = Eproton - massp;
	return mb2cm * Amax_QGSJET(Tp) * F_QGSJET(Tp, Egamma);
}
/**
 * Calculate the differential cross section for pp->pi0->gamma-ray.
 *
 * This function calculates the pp->pi0->gamma-ray differential cross section
 * function. It includes experimental data for Tp < 1 GeV and QGSJET for Tp >= 1 GeV.
 *
 * @param Eproton - Proton energy in the LAB frame in [GeV]
 * @param Egamma - Energy of the gamma-ray in [GeV]
 * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
 */
double ProtonProton::dsigma_dEgamma_Geant4(double Eproton, double Egamma)
{
	double mb2cm = mubarn * 1e3;
	double Tp = Eproton - massp;
	return mb2cm * Amax_Geant4(Tp) * F_Geant4(Tp, Egamma);
}
/**
 * Calculate the differential cross section for pp->pi0->gamma-ray.
 *
 * This function calculates the pp->pi0->gamma-ray differential cross section
 * function. It includes experimental data for Tp < 1 GeV,
 *  Geant4 for 1 <= Tp <= 50 GeV and Pythia8 for Tp > 50 GeV
 *
 * @param Eproton - Proton energy in the LAB frame in [GeV]
 * @param Egamma - Energy of the gamma-ray in [GeV]
 * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
 */
double ProtonProton::dsigma_dEgamma_Pythia(double Eproton, double Egamma)
{
	double mb2cm = mubarn * 1e3;
	double Tp = Eproton - massp;
	return mb2cm * Amax_Pythia(Tp) * F_Pythia(Tp, Egamma);
}


/**
 * Calculate the peak value of the gamma-ray differential cross section.
 *
 * This function calculates the peak value of the gamma-ray differential cross section
 * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
 * 1 <= Tp <= 100 GeV, it's based on Geant4, and for Tp > 100 GeV, it's based on SIBYLL.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
 */
double ProtonProton::Amax_SIBYLL(double Tp) {

    double theta_p = Tp / massp;
    double Ltheta_p = log(theta_p);
    double Amax = 0.0;

    if (Tp > Tp_th && Tp <= 100.0) {
        Amax = Amax_Geant4(Tp);
    }

    if (Tp > 100.0) {  // GeV
        double b_1 = 10.77;
        double b_2 = -0.412;
        double b_3 = 0.01264;
        Amax = b_1 * pow(theta_p, b_2) * exp(b_3 * pow(Ltheta_p, 2.0)) * sigma_pi_SIBYLL(Tp) / massp;
    }

    return Amax;
}
/**
 * Calculate the peak value of the gamma-ray differential cross section.
 *
 * This function calculates the peak value of the gamma-ray differential cross section
 * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
 * 1 <= Tp <= 100 GeV, it's based on Geant4, and for Tp > 100 GeV, it's based on QGSJET.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
 */
double ProtonProton::Amax_QGSJET(double Tp) {

    double theta_p = Tp / massp;
    double Ltheta_p = log(theta_p);
    double Amax = 0.0;

    if (Tp > Tp_th && Tp <= 100.0) {
        Amax = Amax_Geant4(Tp);
    }

    if (Tp > 100.0) {  // GeV
        double b_1 = 13.16;
        double b_2 = -0.4419;
        double b_3 = 0.01439;
        Amax = b_1 * pow(theta_p, b_2) * exp(b_3 * pow(Ltheta_p, 2.0)) * sigma_pi_QGSJET(Tp) / massp;
    }

    return Amax;
}
/**
 * Calculate the peak value of the gamma-ray differential cross section.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
 */
double ProtonProton::Amax_Geant4(double Tp)
{

    double theta_p = Tp / massp;
    double Ltheta_p = log(theta_p);

    double Amax = 0.0;

    if (Tp > Tp_th && Tp < 1.0) { // GeV
        Amax = 5.9 * sigma_pi_Geant4(Tp) / E_pi_max_LAB(Tp);
    }

    else if (Tp >= 1.0 && Tp < 5.0) { // GeV
        double b_1 = 9.53;
        double b_2 = -0.52;
        double b_3 = 0.054;
        Amax = b_1 * pow(theta_p, b_2) * exp(b_3 * pow(Ltheta_p, 2.0)) * sigma_pi_Geant4(Tp) / massp;
    }

    else //if (Tp >= 5.0) // GeV
	{ 
        double b_1 = 9.13;
        double b_2 = -0.35;
        double b_3 = 9.7e-3;
        Amax = b_1 * pow(theta_p, b_2) * exp(b_3 * pow(Ltheta_p, 2.0)) * sigma_pi_Geant4(Tp) / massp;
    }

    return Amax;
}
/**
 * Calculate the peak value of the gamma-ray differential cross section.
 *
 * This function calculates the peak value of the gamma-ray differential cross section
 * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
 * 1 <= Tp <= 50 GeV, it's based on Geant4, and for Tp > 50 GeV, it's based on Pythia8.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
 */
double ProtonProton::Amax_Pythia(double Tp) {

    double theta_p = Tp / massp;
    double Ltheta_p = log(theta_p);
    double Amax = 0.0;

    if (Tp > Tp_th && Tp <= 50.0) {
        Amax = Amax_Geant4(Tp);
    }

    if (Tp > 50.0) {  // GeV
        double b_1 = 9.06;
        double b_2 = -0.3795;
        double b_3 = 0.01105;
        Amax = b_1 * pow(theta_p, b_2) * exp(b_3 * pow(Ltheta_p, 2.0)) * sigma_pi_Pythia(Tp) / massp;
    }

    return Amax;
}


/**
 * Calculate the shape of the gamma-ray differential cross section function.
 *
 * This function calculates the shape of the gamma-ray differential cross section
 * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
 * Geant4 for 1 <= Tp <= 100 GeV, and SIBYLL for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @param Egamma - Gamma-ray energy in [GeV]
 * @return FF - Shape of the gamma-ray spectrum (unitless)
 */
double ProtonProton::F_SIBYLL(double Tp, double Egamma) {

    double Y = Egamma + pow(masspi0, 2.0) / (4.0 * Egamma);
    double Y0 = Egamma_max(Tp) + pow(masspi0, 2.0) / (4.0 * Egamma_max(Tp));
    double X = (Y - masspi0) / (Y0 - masspi0);
    double C = 3.55 * masspi0 / Y0;

    double FF = 0.0;
    if (X >= 0.0 && X < 1.0 && Tp > 50.0) {  // GeV
        FF = pow(1 - pow(X, 0.5), 3.6) / (1 + X / C);
    } else {
        FF = F_Geant4(Tp, Egamma);
    }

    return FF;
}
/**
 * Calculate the shape of the gamma-ray differential cross section function.
 *
 * This function calculates the shape of the gamma-ray differential cross section
 * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
 * Geant4 for 1 <= Tp <= 100 GeV, and QGSJET for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @param Egamma - Gamma-ray energy in [GeV]
 * @return FF - Shape of the gamma-ray spectrum (unitless)
 */
double ProtonProton::F_QGSJET(double Tp, double Egamma) {

    double Y = Egamma + pow(masspi0, 2.0) / (4.0 * Egamma);
    double Y0 = Egamma_max(Tp) + pow(masspi0, 2.0) / (4.0 * Egamma_max(Tp));
    double X = (Y - masspi0) / (Y0 - masspi0);
    double C = 3.55 * masspi0 / Y0;

    double FF = 0.0;
    if (X >= 0.0 && X < 1.0 && Tp > 50.0) {  // GeV
        FF = pow(1 - pow(X, 0.5), 4.5) / (1 + X / C);
    } else {
        FF = F_Geant4(Tp, Egamma);
    }

    return FF;
}
/**
 * Calculate the shape of the gamma-ray differential cross section function.
 *
 * This function calculates the shape of the gamma-ray
 * differential cross section function for a specific Tp.
 * This function includes the experimental data for Tp < 1 GeV
 * and Geant4 for Tp >= 1 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @param Egamma - Energy of the gamma-ray in [GeV]
 * @return FF - Shape of the gamma-ray spectrum (unitless)
 */
double ProtonProton::F_Geant4(double Tp, double Egamma)
{

	double Y = Egamma + (masspi0 * masspi0) / (4.0 * Egamma);
    double Y0 = Egamma_max(Tp) + (masspi0 * masspi0) / (4.0 * Egamma_max(Tp));
    double X = (Y - masspi0) / (Y0 - masspi0);
    double theta = Tp / massp;
    double kappa = 3.29 - 0.2 * pow(theta, -1.5);
    double q = (Tp - 1.0) / massp;
    double C = 3.0 * masspi0 / Y0;

    double FF;

    if (X >= 0.0 && X < 1.0) {
        if (Tp > Tp_th && Tp < 1.0) { // GeV
            FF = pow(1 - X, kappa);
        } else if (Tp >= 1.0 && Tp <= 4.0) { // GeV
            double mu = 1.25 * pow(q, 1.25) * exp(-1.25 * q);
            double beta = mu + 2.45;
            double gamma = mu + 1.45;
            FF = pow(1 - X, beta) / (pow(1 + X / C, gamma));
        } else if (Tp > 4.0 && Tp <= 20.0) { // GeV
            double mu = 1.25 * pow(q, 1.25) * exp(-1.25 * q);
            double beta = 1.5 * mu + 4.95;
            double gamma = mu + 1.5;
            FF = pow(1 - X, beta) / (pow(1 + X / C, gamma));
        } else if (Tp > 20.0 && Tp <= 100.0) { // GeV
            FF = pow(1 - sqrt(X), 4.2) / (1 + X / C);
        } else if (Tp > 100.0) { // GeV
            FF = pow(1 - sqrt(X), 4.9) / (1 + X / C);
        } else {
            FF = 0.0;
        }
    } else {
        FF = 0.0;
    }

    return FF;
}
/**
 * Calculate the shape of the gamma-ray differential cross section function.
 *
 * This function calculates the shape of the gamma-ray differential cross section
 * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
 * Geant4 for 1 <= Tp <= 50 GeV, and Pythia8 for Tp > 50 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @param Egamma - Gamma-ray energy in [GeV]
 * @return FF - Shape of the gamma-ray spectrum (unitless)
 */
double ProtonProton::F_Pythia(double Tp, double Egamma) {

    double Y = Egamma + pow(masspi0, 2.0) / (4.0 * Egamma);
    double Y0 = Egamma_max(Tp) + pow(masspi0, 2.0) / (4.0 * Egamma_max(Tp));
    double X = (Y - masspi0) / (Y0 - masspi0);
    double C = 3.5 * masspi0 / Y0;

    double FF = 0.0;
    if (X >= 0.0 && X < 1.0 && Tp > 50.0) {  // GeV
        FF = pow(1 - pow(X, 0.5), 4.0) / (1 + X / C);
    } else {
        FF = F_Geant4(Tp, Egamma);
    }

    return FF;
}


/**
 * Calculate the pi0 production cross section.
 *
 * This function calculates the pi0 production cross section by using
 * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 100 GeV,
 * and SIBYLL multiplicity for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_pi0 - Pi0 production cross section in [mb]
 */
double ProtonProton::sigma_pi_SIBYLL(double Tp) {
    double XS_pi0 = sigma_1_pi(Tp) + sigma_2_pi(Tp) + sigma_inel(Tp) * multip_pi0_SIBYLL(Tp);
    return XS_pi0;
}
/**
 * Calculate the pi0 production cross section.
 *
 * This function calculates the pi0 production cross section by using
 * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 100 GeV,
 * and QGSJET multiplicity for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_pi0 - Pi0 production cross section in [mb]
 */
double ProtonProton::sigma_pi_QGSJET(double Tp) {
    double XS_pi0 = sigma_1_pi(Tp) + sigma_2_pi(Tp) + sigma_inel(Tp) * multip_pi0_QGSJET(Tp);
    return XS_pi0;
}
/**
 * Calculate the pi0 production cross section using experimental data and Geant4.
 *
 * This function calculates the pi0 production cross section
 * by using experimental data for Tp <= 2 GeV and Geant4
 * multiplicity for Tp > 2 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_pi0 - Pi0 production cross section in [mb]
 */
double ProtonProton::sigma_pi_Geant4(double Tp)
{
    double XS_pi0 = sigma_1_pi(Tp) + sigma_2_pi(Tp) + sigma_inel(Tp) * multip_pi0_Geant4(Tp);

    return XS_pi0;
}
/**
 * Calculate the pi0 production cross section.
 *
 * This function calculates the pi0 production cross section by using
 * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 50 GeV,
 * and Pythia8 multiplicity for Tp > 50 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_pi0 - Pi0 production cross section in [mb]
 */
double ProtonProton::sigma_pi_Pythia(double Tp) {
    double XS_pi0 = sigma_1_pi(Tp) + sigma_2_pi(Tp) + sigma_inel(Tp) * multip_pi0_Pythia(Tp);
    return XS_pi0;
}




/**
 * Calculate the one pi0 production cross section for Tp <= 2 GeV.
 *
 * This function calculates the one pi0 production cross section
 * for Tp <= 2 GeV. The channel included is pp -> pp(pi0).
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_1_pi - One pi0 production cross section in [mb]
 */
double ProtonProton::sigma_1_pi(double Tp)
{
    double M_RES = 1.1883;  // Resonance effective mass in GeV
    double Gamma_RES = 0.2264;  // Resonance effective width in GeV
    double sigma_0 = 7.66e-3;  // mb

	double XS_1_pi = 0;

    if (Tp > Tp_th && Tp <= 2.0) {  // GeV
        double s = 2.0 * massp * (Tp + 2.0 * massp);
        double X = sqrt(s) - massp;
        double eta = sqrt(
			pow((s - masspi0 * masspi0 - 4.0 * massp * massp), 2.0) - 
			16.0 * masspi0 * masspi0 * massp * massp) / (2.0 * masspi0 * sqrt(s));

        double g_RES = sqrt(M_RES * M_RES * (M_RES * M_RES + Gamma_RES * Gamma_RES));
		double K_RES = sqrt(8)*M_RES*Gamma_RES*g_RES/(mathpi*sqrt(M_RES*M_RES + g_RES));
        double f_BW = massp * K_RES / (pow((X * X - M_RES * M_RES), 2.0) + pow(M_RES * Gamma_RES, 2.0));

        XS_1_pi = sigma_0 * pow(eta, 1.95) * (1.0 + eta + pow(eta, 5.0)) * pow(f_BW, 1.86);  // mb

    }

    return XS_1_pi; // mb
}

/**
 * Calculate the two pion production cross section for Tp <= 2 GeV.
 *
 * This function calculates the two pion production cross section
 * for Tp <= 2 GeV. The channels included here are:
 * 1) p+p -> p+n +(pi+)+(pi0)
 * 2) p+p ->  D  +(pi+)+(pi0)
 * 3) p+p -> p+p +2(pi0)
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS_2_pi - Sum of the pi0 cross sections from the above channels in [mb]
 */
double ProtonProton::sigma_2_pi(double Tp)
{
	double XS_2_pi = 0.0;
	// if (Tp < 0.56) {  // GeV
    //     return 0.0;  // mb
    // }

    if (Tp >= 0.56 && Tp <= 2.0) {  // GeV
        XS_2_pi = 5.7 / (1.0 + exp(-9.3 * (Tp - 1.4)));  // mb
        // return XS_2_pi;
    }

    // if (Tp > 2.0) {  // GeV
    //     return 0.0;  // mb
    // }

    return XS_2_pi;
}


/**
 * Calculate the total inelastic cross section for proton-proton scattering.
 *
 * This function calculates the proton-proton total inelastic cross section
 * based on fitting PDG data, including TOTEM @ LHC.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return XS - Total inelastic cross section in [mb]
 */
double ProtonProton::sigma_inel(double Tp)
{
	double LX = log(Tp / Tp_th);
    double Threshold = max(0.0, (1.0 - pow((Tp_th / Tp), 1.9)));
    double XS = (30.7 - 0.96 * LX + 0.18 * pow(LX, 2.0)) * pow(Threshold, 3.0);

    return XS;
}


// MULTIPLICITIES


/**
 * Calculate the average pi0 production multiplicity.
 *
 * This function calculates the average pi0 production multiplicity given
 * by Geant4 for Tp <= 100 GeV and SIBYLL for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return multip_pi0 - Average pi0 production multiplicity
 */
double ProtonProton::multip_pi0_SIBYLL(double Tp) {

    double multip_pi0 = 0.0;

    if (Tp <= 100.0) {  // GeV
        // Geant4:
        // ------------------------
        multip_pi0 = multip_pi0_Geant4(Tp);
        // ------------------------
    }

    if (Tp > 100.0) {  // GeV
        // SIBYLL:
        // ------------------------
        double a_1 = 5.436;
        double a_2 = 0.254;
        double a_3 = 0.072;
        double a_4 = 0.075;
        double a_5 = 0.166;

        double xi_p = (Tp - 3.0) / massp;
        multip_pi0 = a_1 * pow(xi_p, a_4) * (1.0 + exp(-a_2 * pow(xi_p, a_5)))
                          * (1.0 - exp(-a_3 * pow(xi_p, 0.25)));
        // ------------------------
    }

    return multip_pi0;
}
/**
 * Calculate the average pi0 production multiplicity.
 *
 * This function calculates the average pi0 production multiplicity given
 * by Geant4 for Tp <= 100 GeV and QGSJET for Tp > 100 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return multip_pi0 - Average pi0 production multiplicity
 */
double ProtonProton::multip_pi0_QGSJET(double Tp) {

    double multip_pi0 = 0.0;

    if (Tp <= 100.0) {  // GeV
        // Geant4:
        // ------------------------
        multip_pi0 = multip_pi0_Geant4(Tp);
        // ------------------------
    } else {  // Tp > 100.0:  // GeV
        // QGSJET:
        // ------------------------
        double a_1 = 0.908;
        double a_2 = 0.0009;
        double a_3 = 6.089;
        double a_4 = 0.176;
        double a_5 = 0.448;

        double xi_p = (Tp - 3.0) / massp;
        multip_pi0 = a_1 * pow(xi_p, a_4) * (1.0 + exp(-a_2 * pow(xi_p, a_5)))
            * (1.0 - exp(-a_3 * pow(xi_p, 0.25)));
        // ------------------------
    }

    return multip_pi0;
}
/**
 * Calculate the average pi0 production multiplicity given by Geant4 for Tp >= 1 GeV.
 *
 * This function calculates the average pi0 production multiplicity given by Geant4.
 * It is valid for Tp >= 1 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return multip_pi0 - Average pi0 production multiplicity
 */
double ProtonProton::multip_pi0_Geant4(double Tp)
{
	double multip_pi0 = 0;
	// if (Tp <= 2.0) {  // GeV
    //     return 0.0;  // mb
    // }

    if (Tp > 2.0 && Tp < 5.0) {  // GeV
        double Qp = (Tp - Tp_th) / massp;
        multip_pi0 = -6.0e-3 + 0.237 * Qp - 0.023 * pow(Qp, 2.0);
        // return multip_pi0;
    }

    if (Tp >= 5.0) {  // GeV
        // Geant4 Parameters:
        double a_1 = 0.728;
        double a_2 = 0.596;
        double a_3 = 0.491;
        double a_4 = 0.2503;
        double a_5 = 0.117;

        double xi_p = (Tp - 3.0) / massp;
        multip_pi0 = a_1 * pow(xi_p, a_4) * (1.0 + exp(-a_2 * pow(xi_p, a_5)))
                          * (1.0 - exp(-a_3 * pow(xi_p, 0.25)));
        // return multip_pi0;
    }

    return multip_pi0;
}
/**
 * Calculate the average pi0 production multiplicity.
 *
 * This function calculates the average pi0 production multiplicity given
 * by Geant4 for Tp <= 50 GeV and Pythia 8 for Tp > 50 GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return multip_pi0 - Average pi0 production multiplicity
 */
double ProtonProton::multip_pi0_Pythia(double Tp) {

    double multip_pi0 = 0.0;
    if (Tp <= 50.0) {
        // Geant4:
        // ------------------------
        multip_pi0 = multip_pi0_Geant4(Tp);
        // ------------------------
    } else {
        // Pythia 8:
        // ------------------------
        double a_1 = 0.652;
        double a_2 = 0.0016;
        double a_3 = 0.488;
        double a_4 = 0.1928;
        double a_5 = 0.483;

        double xi_p = (Tp - 3.0) / massp;
        multip_pi0 = a_1 * pow(xi_p, a_4) * (1.0 + exp(-a_2 * pow(xi_p, a_5))) * (1.0 - exp(-a_3 * pow(xi_p, 0.25)));
        // ------------------------
    }
    return multip_pi0;
}

/**
 * Calculate the maximum gamma-ray energy allowed by kinematics in the LAB frame.
 *
 * This function calculates the maximum gamma-ray energy allowed by kinematics
 * in the LAB frame. Tp and Eg_max are in GeV.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Eg_max - Maximum gamma-ray energy in [GeV]
 */
double ProtonProton::Egamma_max(double Tp)
{
	double gamma_pi_LAB = E_pi_max_LAB(Tp) / masspi0;
    double Beta_pi_LAB = sqrt(1.0 - pow(gamma_pi_LAB, -2.0));
    double Eg_max = (masspi0 / 2.0) * gamma_pi_LAB * (1.0 + Beta_pi_LAB);

    return Eg_max;
}

/**
 * Calculate the maximum pi0 energy allowed by kinematics in the LAB frame.
 *
 * This function calculates the maximum pi0 energy allowed by kinematics
 * in the LAB frame.
 *
 * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
 * @return Epi_maxLAB - Maximum pi0 energy in [GeV]
 */
double ProtonProton::E_pi_max_LAB(double Tp)
{
	double s = 2.0 * massp * (Tp + 2.0 * massp);
    double gamma_CM = (Tp + 2.0 * massp) / sqrt(s);
    double E_pi_CM = (s - 4.0 * massp * massp + masspi0 * masspi0) / (2.0 * sqrt(s));
    double P_pi_CM = sqrt(pow(E_pi_CM, 2.0) - pow(masspi0, 2.0));
    double Beta_CM = sqrt(1.0 - pow(gamma_CM, -2.0));

    double Epi_maxLAB = gamma_CM * (E_pi_CM + P_pi_CM * Beta_CM);  // in GeV
    return Epi_maxLAB;
}