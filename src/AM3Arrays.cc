#include "AM3/AM3Arrays.h"
#include "AM3/global_defs.h"
#include "AM3/consts.h"
#include <iostream>

using namespace std;

AM3Arrays::AM3Arrays() 
	: mec2_erg(8.187111168006826e-07), erg2eV(624149596175.2113)
{

	dlnE = 0.1; // D_X;
	nbins_pho = 620; //NBINS_PHO;
	ind_min_energy_pho = 280; // -XI
	nbins_lep = nbins_pho - ind_min_energy_pho;
	nbins_had = nbins_lep - 26;
	ind_min_energy_nu = 150; // -XN
	nbins_nu = nbins_had + ind_min_energy_nu;
	nbins_lep_hadgrid = nbins_lep;
	nbins_pho_hadgrid = nbins_pho;
	ind_min_energy_lep_hadgrid = 76; //-H_XI_L;
	ind_min_energy_pho_hadgrid = ind_min_energy_lep_hadgrid + ind_min_energy_pho; //-H_XI_PH;
	
	// factor 1e6
	// index_CRIT_KN = int(log(510998)/dlnE );
	// index_CRIT_KN = 2 * 76; // 76 is maybe log(mec^2/1GeV)/dlnE ??
	// initial grid length of photon grid up to approx (mec^2)^2 = 1TeV
	index_BIN_KN = 280 + 69 + 5;

	arrays_on_had_grid = {
		protons, neutrons, 
		pion_plus, pion_minus, pion_0,
		pion_plus_pg, pion_minus_pg, pion_0_pg, 
		pion_plus_pp, pion_minus_pp, pion_0_pp,
		muon_plus_left, muon_plus_right, muon_minus_left, muon_minus_right,
		muon_plus_left_pg, muon_plus_right_pg, 
		muon_minus_left_pg, muon_minus_right_pg, 
		muon_plus_left_pp, muon_plus_right_pp,
		muon_minus_left_pp, muon_minus_right_pp
	};
	arrays_on_lep_grid = {
		electrons, positrons, pairs,
		pairs_in, pairs_bh, pairs_pair, pairs_pg, pairs_pp
	};
	arrays_on_pho_grid = {
		photons,
		photons_except_injected,
		photons_insy,
		photons_inic,
		photons_bhsy,
		photons_bhic,
		photons_pairsy,
		photons_pairic,
		photons_pgsy,
		photons_pgic,
		photons_ppsy,
		photons_ppic,
		photons_pi0,
		photons_pi0_pg,
		photons_pi0_pp,
		photons_psy,
		photons_pic,
		photons_pisy,
		photons_piic,
		photons_musy,
		photons_muic,
		photons_inj,
		photons_on_had_grid
	};
	arrays_on_nu_grid = {
		neutrino_el, neutrino_el_anti,
		neutrino_mu, neutrino_mu_anti,
		neutrino_el_pg, neutrino_el_anti_pg,
		neutrino_mu_pg, neutrino_mu_anti_pg,
		neutrino_el_pp, neutrino_el_anti_pp,
		neutrino_mu_pp, neutrino_mu_anti_pp
	}; 
	// resize + fill energy grids
	update_energy_grids();
	// init particle arrays
	init_empty_particle_arrays();
	// resize particle arrays
	resize_particle_arrays();
	// fill particle with zeros
	clear_all_particle_arrays();
}

void AM3Arrays::update_energy_grids()
{
	egrid_lep.resize(nbins_lep);
	for (int i = 0; i < nbins_lep; i++){
		egrid_lep[i] = exp(i*dlnE);}
		
	egrid_pho.resize(nbins_pho);
	for (int i = 0; i < nbins_pho; i++){
		egrid_pho[i] = exp((i-ind_min_energy_pho)*dlnE);}

	egrid_had.resize(nbins_had);
	for (int i = 0; i < nbins_had; i++){
		egrid_had[i] = exp(i*dlnE);}

	egrid_nu.resize(nbins_nu);
	for (int i = 0; i < nbins_nu; i++){
		egrid_nu[i] = exp((i-ind_min_energy_nu)*dlnE);}

	egrid_had_leptons.resize(nbins_lep_hadgrid);
	for (int i = 0; i < nbins_lep_hadgrid; i++){
		egrid_had_leptons[i] = exp((i-ind_min_energy_lep_hadgrid)*dlnE);}
	
	egrid_had_photons.resize(nbins_pho_hadgrid);
	for (int i = 0; i < nbins_pho_hadgrid; i++){
		egrid_had_photons[i] = exp((i-ind_min_energy_pho_hadgrid)*dlnE);
	}
}

void AM3Arrays::update_energy_grid_parameters(
	double Egamma_min_eV, double Enu_min_eV, double E_max_eV)
{
	// maximum energy
	double mec2_eV = 511e3;
	nbins_lep = (int)(log(E_max_eV/mec2_eV)/dlnE);
	if (nbins_lep%2) nbins_lep += 1;
	nbins_had = (int)(log(E_max_eV/1e9)/dlnE);
	if (nbins_had%2) nbins_had += 1;
	// minimum energy
	ind_min_energy_pho = (int)(log(mec2_eV/Egamma_min_eV)/dlnE);
	nbins_pho = nbins_lep + ind_min_energy_pho;
	if (nbins_pho%2) nbins_pho += 1;
	ind_min_energy_nu = (int)(log(1e9/Enu_min_eV)/dlnE);
	nbins_nu = nbins_had + ind_min_energy_nu;
	if (nbins_nu%2) nbins_nu += 1;

	// grids with hadronic anchor (same length, but different origin)
	nbins_lep_hadgrid = nbins_lep;
	ind_min_energy_lep_hadgrid = 1 + (int)(log(1e9/mec2_eV)/dlnE);
	nbins_pho_hadgrid = nbins_pho;
	ind_min_energy_pho_hadgrid = 1 + (int)(log(1e9/Egamma_min_eV)/dlnE);
	
	index_BIN_KN = ind_min_energy_pho + (int)(log(1e3/masse)/dlnE);
}


void AM3Arrays::init_empty_particle_arrays()
{
	for (auto& vecRef : arrays_on_had_grid) {
		vecRef.get() = {};
	}
	for (auto& vecRef : arrays_on_lep_grid) {
		vecRef.get() = {};
	}
	for (auto& vecRef : arrays_on_pho_grid) {
		vecRef.get() = {};
	}
	for (auto& vecRef : arrays_on_nu_grid) {
		vecRef.get() = {};
	}

}

void AM3Arrays::resize_particle_arrays()
{
	for (auto& vecRef : arrays_on_had_grid) {
		vecRef.get().resize(nbins_had);
	}
	for (auto& vecRef : arrays_on_lep_grid) {
		vecRef.get().resize(nbins_lep);
	}
	for (auto& vecRef : arrays_on_pho_grid) {
		vecRef.get().resize(nbins_pho);
	}
	for (auto& vecRef : arrays_on_nu_grid) {
		vecRef.get().resize(nbins_nu);
	}
};

void AM3Arrays::clear_all_particle_arrays()
{
	for (auto& vecRef : arrays_on_had_grid) {
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
	for (auto& vecRef : arrays_on_lep_grid) {
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
	for (auto& vecRef : arrays_on_pho_grid) {
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
	for (auto& vecRef : arrays_on_nu_grid) {
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}


// multiply a src term with 1/Rate_SSC_CGS and an alpha term with T_SSC_CGS
double AM3Arrays::Grid_Had2Lep(int i, vector<double> val, int nmin, int nmax)
{
	double res = 0.0;
	double origin_ratio = log(masse/1/*GeV*/) / dlnE; // = -75.6
	double shifted_ind = i + ind_min_energy_lep_hadgrid + origin_ratio; // =i+0.4
	int lower_ind = floor(shifted_ind); // = i

	if (lower_ind > nmin && lower_ind < nmax - 1)
	{
		double fraction_ind = shifted_ind - lower_ind;
		double second_order = 0.5 * fraction_ind * (1-fraction_ind) * dlnE;
		double weight = fraction_ind + second_order;
		// 0.6 of lower bin and 0.4 of upper bin
		res = ( (1.0 - weight) * val[lower_ind] + weight * val[lower_ind+1] );
	}
	return res;
}
// multiply a density with n_SSC_CGS
double AM3Arrays::Grid_Lep2Had(int i, vector<double> val, int nmin, int nmax)
{
	double res = 0.0;
	double origin_ratio = log(masse/1/*GeV*/) / dlnE; // = -75.6
	double shifted_ind = i - ind_min_energy_lep_hadgrid - origin_ratio; // =i-0.4
	int lower_ind = floor(shifted_ind); // = i - 1

	if (lower_ind > nmin && lower_ind < nmax - 1)
	{
		double fraction_ind = shifted_ind - lower_ind; // 0.6
		double second_order = 0.5 * fraction_ind * (1-fraction_ind) * dlnE;
		double weight = fraction_ind + second_order;
		// 0.4 of lower bin and 0.6 of upper bin
		res = ( (1.0 - weight) * val[lower_ind] + weight * val[lower_ind+1] );
	}
	return res;
}

// multiply a src term with 1/Rate_SSC_CGS and an alpha term with T_SSC_CGS
double AM3Arrays::Grid_Had2Lep(int i, Eigen::VectorXd &val, int nmin, int nmax)
{
	double res = 0.0;
	double origin_ratio = log(masse/1/*GeV*/) / dlnE; // = -75.6
	double shifted_ind = i + ind_min_energy_lep_hadgrid + origin_ratio; // =i+0.4
	int lower_ind = floor(shifted_ind); // = i

	if (lower_ind > nmin && lower_ind < nmax - 1)
	{
		double fraction_ind = shifted_ind - lower_ind;
		double second_order = 0.5 * fraction_ind * (1-fraction_ind) * dlnE;
		double weight = fraction_ind + second_order;
		// 0.6 of lower bin and 0.4 of upper bin
		res = ( (1.0 - weight) * val(lower_ind) + weight * val(lower_ind+1) );
	}
	return res;
}
// multiply a density with n_SSC_CGS
double AM3Arrays::Grid_Lep2Had(int i, Eigen::VectorXd &val, int nmin, int nmax)
{
	double res = 0.0;
	double origin_ratio = log(masse/1/*GeV*/) / dlnE; // = -75.6
	double shifted_ind = i - ind_min_energy_lep_hadgrid - origin_ratio; // =i-0.4
	int lower_ind = floor(shifted_ind); // = i - 1

	if (lower_ind > nmin && lower_ind < nmax - 1)
	{
		double fraction_ind = shifted_ind - lower_ind; // 0.6
		double second_order = 0.5 * fraction_ind * (1-fraction_ind) * dlnE;
		double weight = fraction_ind + second_order;
		// 0.4 of lower bin and 0.6 of upper bin
		res = ( (1.0 - weight) * val(lower_ind) + weight * val(lower_ind+1) );
	}
	return res;
}



int AM3Arrays::eV_to_lep_grid_index(double E_eV){
	return (int)(log(E_eV/mec2_erg/erg2eV)/dlnE);}

int AM3Arrays::eV_to_photon_grid_index(double E_eV){
	return (int)(log(E_eV/mec2_erg/erg2eV)/dlnE + ind_min_energy_pho);}

int AM3Arrays::eV_to_had_grid_index(double E_eV){
	return (int)(log(E_eV/1e9)/dlnE);}

int AM3Arrays::eV_to_neutrino_grid_index(double E_eV){
	return (int)(log(E_eV/1e9)/dlnE + ind_min_energy_nu);}