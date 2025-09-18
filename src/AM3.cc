#include "AM3/AM3.h"
#include "AM3/global_defs.h"
#include "AM3/consts.h"
#include <iostream>
#include <tuple>

using namespace std;

AM3::AM3()
	: rp(), dat(), sim(rp, dat), mec2_erg(8.187111168006826e-07), erg2eV(624149596175.2113)
{
	update_energy_grid(
		1e-8, // eV = min photon energy
		1e3, // eV = min neutrino energy
		1e22 // eV = max energy for all particles
);
};


// #############################################################################
// #############################################################################
// general functions
// #############################################################################
// #############################################################################

void AM3::init_kernels(bool verbose = true)
{
	sim.init_kernels(verbose);
}

void AM3::clear_particle_densities()
{
	sim.clear_particle_densities();
}

void AM3::clear_am3()
{
	sim.clear_am3();
}

void AM3::evolve_step()
{
	sim.evolve_step();
}

void AM3::init_shared_kernels(AM3 &existing_am3, bool verbose = false)
{
	
	// set switches equal
	sim.process_electron_compton = existing_am3.sim.process_electron_compton;
	sim.process_electron_compton_emission = existing_am3.sim.process_electron_compton_emission;
	sim.process_electron_compton_cooling = existing_am3.sim.process_electron_compton_cooling;
	sim.optimize_compton_emission_emin = existing_am3.sim.optimize_compton_emission_emin;
	sim.optimize_compton_target_emax = existing_am3.sim.optimize_compton_target_emax;
	sim.optimize_compton_emission_grid = existing_am3.sim.optimize_compton_emission_grid;
	sim.optimize_compton_target_grid = existing_am3.sim.optimize_compton_target_grid;

	sim.process_annihilation = existing_am3.sim.process_annihilation;
	sim.process_annihilation_cooling = existing_am3.sim.process_annihilation_cooling;
	sim.process_annihilation_emission = existing_am3.sim.process_annihilation_emission;
	sim.optimize_annihilation_pair_emission = existing_am3.sim.optimize_annihilation_pair_emission;

	sim.process_bethe_heitler = existing_am3.sim.process_bethe_heitler;
	sim.process_bethe_heitler_emission = existing_am3.sim.process_bethe_heitler_emission;
	sim.process_bethe_heitler_cooling = existing_am3.sim.process_bethe_heitler_cooling;
	sim.optimize_bethe_heitler_outgoing_pairs_grid = existing_am3.sim.optimize_bethe_heitler_outgoing_pairs_grid;
	sim.optimize_bethe_heitler_incoming_protons_min = existing_am3.sim.optimize_bethe_heitler_incoming_protons_min;
	sim.optimize_bethe_heitler_target_photon_max = existing_am3.sim.optimize_bethe_heitler_target_photon_max;

	sim.process_photopion = existing_am3.sim.process_photopion;
	sim.process_photopion_emission = existing_am3.sim.process_photopion_emission;
	sim.process_photopion_cooling = existing_am3.sim.process_photopion_cooling;
	sim.process_photopion_photon_loss = existing_am3.sim.process_photopion_photon_loss;
	sim.optimize_photopion_target_photon_grid = existing_am3.sim.optimize_photopion_target_photon_grid;
	sim.optimize_photopion_target_photon_max = existing_am3.sim.optimize_photopion_target_photon_max;

	

	// set energy grid the same Egamma_min_eV, Enu_min_eV, E_max_eV
	
	update_energy_grid(
		existing_am3.dat.egrid_pho[0] * mec2_erg*erg2eV,
		existing_am3.dat.egrid_nu[0] * 1e9,
		existing_am3.dat.egrid_had[dat.nbins_had - 1] * 1e9
	);

	// make shared pointers and init kernels
	// existing_am3_copy.set_verbosity_level(1);
	sim.init_shared_kernels(
		existing_am3.sim.ph.oComp.voM_KER_IC_s_diffG,
		existing_am3.sim.ph.oComp.KER_IC_s_tot,
		existing_am3.sim.ph.oPair.KER_phibarD,
		existing_am3.sim.ph.oPair.KER_RggD1pair,
		existing_am3.sim.ph.oPair.KER_outerPP,
		existing_am3.sim.ph.oPair.KER_innerPP,
		existing_am3.sim.ph.oBH.voM_KER_BH_LGen,
		existing_am3.sim.ph.oBH.KER_BH_LOSS,
		existing_am3.sim.ph.oPhotoPion.voM_KER_PhotoPion_res_PiGen,
		existing_am3.sim.ph.oPhotoPion.voM_KER_PhotoPion_dir_PiGen,
		existing_am3.sim.ph.oPhotoPion.voM_KER_PhotoPion_multi_PiGen,
		existing_am3.sim.ph.oPhotoPion.KER_FPGapn,
		existing_am3.sim.ph.oPhotoPion.KER_FPGara,
		verbose
	);

}


void AM3::estimate_memory_usage(){sim.estimate_memory_usage();}

double AM3::get_verbosity_level(){return sim.verbose;}
void AM3::set_verbosity_level(bool v){sim.update_verbosity(v);}



// #############################################################################
// #############################################################################
// functions to turn on and off different processes
// #############################################################################
// #############################################################################

void AM3::print_process_switches(){
	sim.print_process_switches();}

void AM3::set_lep_optimizer_on(){
    std::cout<<"turned on lep_optimzer switches " <<std::endl;
	// ### IC
	// - ignore photon sink
	set_process_compton_photon_energy_loss(false);
	// - continuous electron cooling (instead of loss+src terms) 
	//   -> use new solver (old solver has always loss+src terms)
	// fast photon production kernel (with parameters from below)
	// - min. energy of IC photon spectrum grid (omit lowest energy part)
	set_optimize_compton_emission_emin(1e-3); // value from Shans optimisation 
	// - reduce kernel grid by factor 2 and interpolate
	set_optimize_compton_emission_grid(true); 
	// - ignore target photons above mec2 due to KN suppression
	set_optimize_compton_target_emax(1e6); // until electron mass
	// - reduce input photon grid by factor 2
	set_optimize_compton_target_grid(true);
	// ### pair prod./annihil.
	// - ignore e- + e+ -> gamma gamma : anyways not included
	// - use 7 bin approx. for kernel for gamma+gamma -> e- + e+
	set_optimize_annihilation_pair_emission(true);
	// ### solver
	// solver_ignoreCurrentLosses = lep_opt; -> now taken care of by solver
}

void AM3::set_had_optimizer_on(){
	std::cout<<"turned on had_optimzer switches" <<std::endl;
	// ### Bethe-Heitler
	// fast e+/- production kernel (with parameters from below)
	// - reduce kernel grid by factor 2 and interpolate
	set_optimize_bethe_heitler_outgoing_pairs_grid(true);
	// - min. energy of proton spectrum grid (omit lowest energy part)
	set_optimize_bethe_heitler_incoming_protons_min(1e12);
	// - ignore target photons above mec2
	set_optimize_bethe_heitler_target_photon_max(1e6);
	// - ignore photon loss term (not implemented in any case)
	// - ignore proton loss term (be careful in photon dense environments)
	set_process_bethe_heitler_cooling(false);
	// ### photo-pion
	// fast pion production kernel (with parameters from below)
	// - reduce kernel grid by factor 2 
	set_optimize_photopion_target_photon_grid(true);
	// - ignore target photons above mec2
	set_optimize_photopion_target_photon_max(1e6);
	// ignore photon loss term
	set_process_photopion_photon_loss(false);
}



bool AM3::get_estimate_max_energies(){
	return sim.estimate_max_energies;}

bool AM3::get_process_parse_sed(){
	return sim.process_parse_sed;}

bool AM3::get_process_hadronic(){
	return sim.process_hadronic;}

bool AM3::get_process_merge_positrons_into_electrons(){
	return sim.process_merge_positrons_into_electrons;}

bool AM3::get_process_escape(){
	return sim.process_escape;}

bool AM3::get_process_adiabatic_cooling(){
	return sim.process_adiabatic_cooling;}

bool AM3::get_process_expansion(){
	return sim.process_expansion;}

// Syn
bool AM3::get_process_electron_syn(){
	return sim.process_electron_syn;}

bool AM3::get_process_electron_syn_emission(){
	return sim.process_electron_syn_emission;}

bool AM3::get_process_electron_syn_cooling(){
	return sim.process_electron_syn_cooling;}

bool AM3::get_process_quantum_syn(){
	return sim.process_quantum_syn;}

bool AM3::get_process_quantum_syn_cooling(){
	return sim.process_quantum_syn_cooling;}

bool AM3::get_process_ssa(){
	return sim.process_ssa;}

bool AM3::get_process_proton_syn(){
	return sim.process_proton_syn;}

bool AM3::get_process_proton_syn_emission(){
	return sim.process_proton_syn_emission;}

bool AM3::get_process_proton_syn_cooling(){
	return sim.process_proton_syn_cooling;}

bool AM3::get_process_pion_syn(){
	return sim.process_pion_syn;}

bool AM3::get_process_pion_syn_emission(){
	return sim.process_pion_syn_emission;}

bool AM3::get_process_pion_syn_cooling(){
	return sim.process_pion_syn_cooling;}

bool AM3::get_process_muon_syn(){
	return sim.process_muon_syn;}

bool AM3::get_process_muon_syn_emission(){
	return sim.process_muon_syn_emission;}

bool AM3::get_process_muon_syn_cooling(){
	return sim.process_muon_syn_cooling;}



// IC
bool AM3::get_process_electron_compton(){
	return sim.process_electron_compton;}

bool AM3::get_process_electron_compton_emission(){
	return sim.process_electron_compton_emission;}

bool AM3::get_process_electron_compton_cooling(){
	return sim.process_electron_compton_cooling;}

bool AM3::get_process_compton_photon_energy_loss(){
	return sim.process_compton_photon_energy_loss;}

bool AM3::get_process_proton_compton(){
	return sim.process_proton_compton;}

bool AM3::get_process_proton_compton_emission(){
	return sim.process_proton_compton_emission;}

bool AM3::get_process_proton_compton_cooling(){
	return sim.process_proton_compton_cooling;}

bool AM3::get_process_pion_compton(){
	return sim.process_pion_compton;}

bool AM3::get_process_pion_compton_emission(){
	return sim.process_pion_compton_emission;}

bool AM3::get_process_pion_compton_cooling(){
	return sim.process_pion_compton_cooling;}

bool AM3::get_process_muon_compton(){
	return sim.process_muon_compton;}

bool AM3::get_process_muon_compton_emission(){
	return sim.process_muon_compton_emission;}

bool AM3::get_process_muon_compton_cooling(){
	return sim.process_muon_compton_cooling;}

// sec decay
bool AM3::get_process_pion_decay(){
	return sim.process_pion_decay;}

bool AM3::get_process_muon_decay(){
	return sim.process_muon_decay;}

// pairs
bool AM3::get_process_annihilation(){
	return sim.process_annihilation;}

bool AM3::get_process_annihilation_cooling(){
	return sim.process_annihilation_cooling;}

bool AM3::get_process_annihilation_pair_emission(){
	return sim.process_annihilation_emission;}

// BH
bool AM3::get_process_bethe_heitler(){
	return sim.process_bethe_heitler;}

bool AM3::get_process_bethe_heitler_emission(){
	return sim.process_bethe_heitler_emission;}

bool AM3::get_process_bethe_heitler_cooling(){
	return sim.process_bethe_heitler_cooling;}
	
// photo pion
bool AM3::get_process_photopion(){
	return sim.process_photopion;}
	
bool AM3::get_process_photopion_emission(){
	return sim.process_photopion_emission;}
	
bool AM3::get_process_photopion_cooling(){
	return sim.process_photopion_cooling;}
	
bool AM3::get_process_photopion_photon_loss(){
	return sim.process_photopion_photon_loss;}
	
// p-p
bool AM3::get_process_pp(){
	return sim.process_pp;}
	
bool AM3::get_process_pp_emission(){
	return sim.process_pp_emission;}
	
bool AM3::get_process_pp_emission_pi0_into_cascade(){
	return sim.process_pp_emission_pi0_into_cascade;}
	
bool AM3::get_process_pp_cooling(){
	return sim.process_pp_cooling;}

// optimisations / parameters
// IC
double AM3::get_optimize_compton_emission_emin(){
	return dat.egrid_pho[sim.optimize_compton_emission_emin] * mec2_erg*erg2eV;}
	
double AM3::get_optimize_compton_target_emax(){
	return dat.egrid_pho[sim.optimize_compton_target_emax] * mec2_erg*erg2eV;}

bool AM3::get_optimize_compton_emission_grid(){
	return bool(sim.optimize_compton_emission_grid);}

bool AM3::get_optimize_compton_target_grid(){
	return bool(sim.optimize_compton_target_grid);}

// pair
bool AM3::get_optimize_annihilation_pair_emission(){
	return sim.optimize_annihilation_pair_emission;}

double AM3::get_annihilation_pair_emission_max_com_energy(){
	return dat.egrid_pho[sim.annihilation_pair_emission_max_com_energy] * mec2_erg*erg2eV;}

// BH
bool AM3::get_optimize_bethe_heitler_outgoing_pairs_grid(){
	return sim.optimize_bethe_heitler_outgoing_pairs_grid;}

double AM3::get_optimize_bethe_heitler_incoming_protons_min(){
	return dat.egrid_had[sim.optimize_bethe_heitler_incoming_protons_min]* 1e9;}

double AM3::get_optimize_bethe_heitler_target_photon_max(){
	return dat.egrid_pho[sim.optimize_bethe_heitler_target_photon_max] * mec2_erg*erg2eV;}

// photo pion
bool AM3::get_optimize_photopion_target_photon_grid(){
	return sim.optimize_photopion_target_photon_grid;}

double AM3::get_optimize_photopion_target_photon_max(){
	return dat.egrid_pho[sim.optimize_photopion_target_photon_max] * mec2_erg*erg2eV;}

// p-p
int AM3::get_pp_model_charged_pions(){
	return sim.pp_model_charged_pions;}

int AM3::get_pp_model_neutral_pions(){
	return sim.pp_model_neutral_pions;}

double AM3::get_pp_transition_energy_to_delta_approx(){
	return sim.pp_transition_energy_to_delta_approx * 1e9;}

// solver
bool AM3::get_solver_simpleqintegration(){
	return sim.solver_simpleqintegration;}

double AM3::get_solver_threshold_cool_dom(){
	return sim.solver_threshold_cool_dom;}

double AM3::get_solver_threshold_esc_dom(){
	return sim.solver_threshold_esc_dom;}

double AM3::get_solver_threshold_matrix(){
	return sim.solver_threshold_matrix;}




//  SETTER

void AM3::set_estimate_max_energies(bool new_value){
	sim.estimate_max_energies = new_value;}

void AM3::set_process_parse_sed(bool new_value){
	sim.process_parse_sed = new_value;}

void AM3::set_process_hadronic(bool new_value){
	sim.process_hadronic = new_value;}

void AM3::set_process_merge_positrons_into_electrons(bool new_value){
	sim.process_merge_positrons_into_electrons = new_value;}

void AM3::set_process_escape(bool new_value){
	sim.process_escape = new_value;}

void AM3::set_process_adiabatic_cooling(bool new_value){
	sim.process_adiabatic_cooling = new_value;}

void AM3::set_process_expansion(bool new_value){
	sim.process_expansion = new_value;}

// Syn
void AM3::set_process_electron_syn(bool new_value){
	sim.process_electron_syn = new_value;}

void AM3::set_process_electron_syn_emission(bool new_value){
	sim.process_electron_syn_emission = new_value;}

void AM3::set_process_electron_syn_cooling(bool new_value){
	sim.process_electron_syn_cooling = new_value;}

void AM3::set_process_quantum_syn(bool new_value){
	sim.process_quantum_syn = new_value;}

void AM3::set_process_quantum_syn_cooling(bool new_value){
	sim.process_quantum_syn_cooling = new_value;}

void AM3::set_process_ssa(bool new_value){
	sim.process_ssa = new_value;}

void AM3::set_process_proton_syn(bool new_value){
	sim.process_proton_syn = new_value;}

void AM3::set_process_proton_syn_emission(bool new_value){
	sim.process_proton_syn_emission = new_value;}

void AM3::set_process_proton_syn_cooling(bool new_value){
	sim.process_proton_syn_cooling = new_value;}

void AM3::set_process_pion_syn(bool new_value){
	sim.process_pion_syn = new_value;}

void AM3::set_process_pion_syn_emission(bool new_value){
	sim.process_pion_syn_emission = new_value;}

void AM3::set_process_pion_syn_cooling(bool new_value){
	sim.process_pion_syn_cooling = new_value;}

void AM3::set_process_muon_syn(bool new_value){
	sim.process_muon_syn = new_value;}

void AM3::set_process_muon_syn_emission(bool new_value){
	sim.process_muon_syn_emission = new_value;}

void AM3::set_process_muon_syn_cooling(bool new_value){
	sim.process_muon_syn_cooling = new_value;}


// IC
void AM3::set_process_electron_compton(bool new_value){
	sim.process_electron_compton = new_value;}

void AM3::set_process_electron_compton_emission(bool new_value){
	sim.process_electron_compton_emission = new_value;}

void AM3::set_process_electron_compton_cooling(bool new_value){
	sim.process_electron_compton_cooling = new_value;}

void AM3::set_process_compton_photon_energy_loss(bool new_value){
	sim.process_compton_photon_energy_loss = new_value;}

void AM3::set_process_proton_compton(bool new_value){
	sim.process_proton_compton = new_value;}

void AM3::set_process_proton_compton_emission(bool new_value){
	sim.process_proton_compton_emission = new_value;}

void AM3::set_process_proton_compton_cooling(bool new_value){
	sim.process_proton_compton_cooling = new_value;}

void AM3::set_process_pion_compton(bool new_value){
	sim.process_pion_compton = new_value;}

void AM3::set_process_pion_compton_emission(bool new_value){
	sim.process_pion_compton_emission = new_value;}

void AM3::set_process_pion_compton_cooling(bool new_value){
	sim.process_pion_compton_cooling = new_value;}

void AM3::set_process_muon_compton(bool new_value){
	sim.process_muon_compton = new_value;}

void AM3::set_process_muon_compton_emission(bool new_value){
	sim.process_muon_compton_emission = new_value;}

void AM3::set_process_muon_compton_cooling(bool new_value){
	sim.process_muon_compton_cooling = new_value;}

//  decays
void AM3::set_process_pion_decay(bool new_value){
	sim.process_pion_decay = new_value;}

void AM3::set_process_muon_decay(bool new_value){
	sim.process_muon_decay = new_value;}

//  pair
void AM3::set_process_annihilation(bool new_value){
	sim.process_annihilation = new_value;}

void AM3::set_process_annihilation_cooling(bool new_value){
	sim.process_annihilation_cooling = new_value;}

void AM3::set_process_annihilation_pair_emission(bool new_value){
	sim.process_annihilation_emission = new_value;}

// BH
void AM3::set_process_bethe_heitler(bool new_value){
	sim.process_bethe_heitler = new_value;}

void AM3::set_process_bethe_heitler_emission(bool new_value){
	sim.process_bethe_heitler_emission = new_value;}

void AM3::set_process_bethe_heitler_cooling(bool new_value){
	sim.process_bethe_heitler_cooling = new_value;}

// photo pion
void AM3::set_process_photopion(bool new_value){
	sim.process_photopion = new_value;}

void AM3::set_process_photopion_emission(bool new_value){
	sim.process_photopion_emission = new_value;}

void AM3::set_process_photopion_cooling(bool new_value){
	sim.process_photopion_cooling = new_value;}

void AM3::set_process_photopion_photon_loss(bool new_value){
	sim.process_photopion_photon_loss = new_value;}

//  p-p
void AM3::set_process_pp(bool new_value){
	sim.process_pp = new_value;}
	
void AM3::set_process_pp_emission(bool new_value){
	sim.process_pp_emission = new_value;}
	
void AM3::set_process_pp_emission_pi0_into_cascade(bool new_value){
	sim.process_pp_emission_pi0_into_cascade = new_value;}
	
void AM3::set_process_pp_cooling(bool new_value){
	sim.process_pp_cooling = new_value;}
	
// optimizations
// IC
void AM3::set_optimize_compton_emission_emin(double new_value){
	// limit optimization range to energy grid
	double mec2_eV = 0.51099895e6;
	double E_max_eV = dat.egrid_pho[dat.nbins_pho - 1]*mec2_eV;
	double Egamma_min_eV = dat.egrid_pho[0]*mec2_eV;
	new_value = max(min(new_value, E_max_eV), Egamma_min_eV);
	// convert to even index
	int index = dat.eV_to_photon_grid_index(new_value);
	if (index%2) index += 1;
	sim.optimize_compton_emission_emin = index;}
	
void AM3::set_optimize_compton_target_emax(double new_value){
	// limit optimization range to energy grid
	double mec2_eV = 0.51099895e6;
	double E_max_eV = dat.egrid_pho[dat.nbins_pho - 1]*mec2_eV;
	double Egamma_min_eV = dat.egrid_pho[0]*mec2_eV;
	new_value = max(min(new_value, E_max_eV), Egamma_min_eV);
	// convert to even index
	int index = dat.eV_to_photon_grid_index(new_value);
	if (index%2) index += 1;
	sim.optimize_compton_target_emax = index;}
	
void AM3::set_optimize_compton_emission_grid(bool new_value){
	sim.optimize_compton_emission_grid = int(new_value);}

void AM3::set_optimize_compton_target_grid(bool new_value){
	sim.optimize_compton_target_grid = int(new_value);}
	
// pair
void AM3::set_optimize_annihilation_pair_emission(bool new_value){
	sim.optimize_annihilation_pair_emission = new_value;}

void AM3::set_annihilation_pair_emission_max_com_energy(double new_value){
	sim.annihilation_pair_emission_max_com_energy = (int)(log(new_value)/dat.dlnE);}

// BH
void AM3::set_optimize_bethe_heitler_outgoing_pairs_grid(bool new_value){
	sim.optimize_bethe_heitler_outgoing_pairs_grid = new_value;}

void AM3::set_optimize_bethe_heitler_incoming_protons_min(double new_value){
	// limit optimization range to energy grid
	double E_max_eV = dat.egrid_had[dat.nbins_had - 1]*1e9;
	double E_min_eV = 1e9;
	new_value = max(min(new_value, E_max_eV), E_min_eV);
	// convert to even index
	int index = dat.eV_to_had_grid_index(new_value);
	if (index%2) index += 1;
	sim.optimize_bethe_heitler_incoming_protons_min = index;}

void AM3::set_optimize_bethe_heitler_target_photon_max(double new_value){
	// limit optimization range to energy grid
	double mec2_eV = 0.51099895e6;
	double E_max_eV = dat.egrid_pho[dat.nbins_pho - 1]*mec2_eV;
	double Egamma_min_eV = dat.egrid_pho[0]*mec2_eV;
	new_value = max(min(new_value, E_max_eV), Egamma_min_eV);
	// convert to even index
	int index = dat.eV_to_photon_grid_index(new_value);
	if (index%2) index += 1;
	sim.optimize_bethe_heitler_target_photon_max = index;}

// photo pion
void AM3::set_optimize_photopion_target_photon_grid(bool new_value){
	sim.optimize_photopion_target_photon_grid = new_value;}

void AM3::set_optimize_photopion_target_photon_max(double new_value){
	// limit optimization range to energy grid
	double mec2_eV = 0.51099895e6;
	double E_max_eV = dat.egrid_pho[dat.nbins_pho - 1]*mec2_eV;
	double Egamma_min_eV = dat.egrid_pho[0]*mec2_eV;
	new_value = max(min(new_value, E_max_eV), Egamma_min_eV);
	// convert to even index
	int index = dat.eV_to_photon_grid_index(new_value);
	if (index%2) index += 1;
	sim.optimize_photopion_target_photon_max = index;}

// p-p
void AM3::set_pp_model_charged_pions(int new_value){
	sim.pp_model_charged_pions = new_value;}

void AM3::set_pp_model_neutral_pions(int new_value){
	sim.pp_model_neutral_pions = new_value;}

void AM3::set_pp_transition_energy_to_delta_approx(double new_value){
	sim.pp_transition_energy_to_delta_approx = 1e-9*new_value;}

// solver
void AM3::set_solver_simpleqintegration(bool new_value){
	sim.solver_simpleqintegration = new_value;}

void AM3::set_solver_threshold_cool_dom(double new_value){
	sim.solver_threshold_cool_dom = new_value;}

void AM3::set_solver_threshold_esc_dom(double new_value){
	sim.solver_threshold_esc_dom = new_value;}

void AM3::set_solver_threshold_matrix(double new_value){
	sim.solver_threshold_matrix = new_value;}


// #############################################################################
// #############################################################################
// functions to get/set physical parameters
// #############################################################################
// #############################################################################

// getters

double AM3::get_mag_field(){return rp.mag_field;}
double AM3::get_escape_timescale(){return rp.escape_timescale;}
double AM3::get_expansion_timescale(){return rp.expansion_timescale;}
double AM3::get_pp_target_proton_density(){return rp.pp_target_proton_density;}
double AM3::get_escape_fraction_pairs(){return rp.escape_fraction_pairs;}
double AM3::get_escape_fraction_photons(){return rp.escape_fraction_photons;}
double AM3::get_escape_fraction_protons(){return rp.escape_fraction_protons;}
double AM3::get_escape_fraction_neutrons(){return rp.escape_fraction_neutrons;}
double AM3::get_escape_fraction_pions(){return rp.escape_fraction_pions;}
double AM3::get_escape_fraction_muons(){return rp.escape_fraction_muons;}
double AM3::get_escape_fraction_neutrinos(){return rp.escape_fraction_neutrinos;}
double AM3::get_solver_time_step(){return rp.dt;}

std::tuple<double, double, double, double, double, double, double, double> 
AM3::get_powerlaw_injection_parameters_electrons() {
    return std::make_tuple(rp.powerlaw_injection_electrons_volume,
						   rp.powerlaw_injection_electrons_luminosity,
						   rp.powerlaw_injection_electrons_emin,
						   rp.powerlaw_injection_electrons_ebreak,
						   rp.powerlaw_injection_electrons_emax,
						   rp.powerlaw_injection_electrons_index,
						   rp.powerlaw_injection_electrons_index_above_break,
						   rp.powerlaw_injection_electrons_cutoff_steepness);
}
std::tuple<double, double, double, double, double, double, double, double> 
AM3::get_powerlaw_injection_parameters_protons() {
    return std::make_tuple(rp.powerlaw_injection_protons_volume,
						   rp.powerlaw_injection_protons_luminosity,
						   rp.powerlaw_injection_protons_emin,
						   rp.powerlaw_injection_protons_ebreak,
						   rp.powerlaw_injection_protons_emax,
						   rp.powerlaw_injection_protons_index,
						   rp.powerlaw_injection_protons_index_above_break,
						   rp.powerlaw_injection_protons_cutoff_steepness);
}

double AM3::get_electron_accel_factor(){
	return rp.electron_accel_factor_for_emax_estimate;}
double AM3::get_proton_accel_factor(){
	return rp.proton_accel_factor_for_emax_estimate;}

// setters

void AM3::set_mag_field(double b)
{
	sim.Update_Mag_Field(b);
}

void AM3::set_expansion_timescale(double t){rp.expansion_timescale=t;}
void AM3::set_pp_target_proton_density(double rho){rp.pp_target_proton_density=rho;}


void AM3::set_escape_timescale(double t){
	rp.escape_timescale=t;
	sim.ph.oEscape.Calc_Escape_Proton();
	sim.ph.oEscape.Calc_Escape_Neutron();
	sim.ph.oEscape.Calc_Escape_Pipm();
	sim.ph.oEscape.Calc_Escape_Mu();
	sim.ph.oEscape.Calc_Escape_Nu();
	sim.ph.oEscape.Calc_Escape_Lep();
	sim.ph.oEscape.Calc_Escape_Phot();
}
void AM3::set_escape_fraction_pairs(double frac){
	rp.escape_fraction_pairs=frac;
	sim.ph.oEscape.Calc_Escape_Lep();
}
void AM3::set_escape_fraction_photons(double frac){
	rp.escape_fraction_photons=frac;
	sim.ph.oEscape.Calc_Escape_Phot();
}
void AM3::set_escape_fraction_protons(double frac){
	rp.escape_fraction_protons=frac;
	sim.ph.oEscape.Calc_Escape_Proton();
}
void AM3::set_escape_fraction_neutrons(double frac){
	rp.escape_fraction_neutrons=frac;
	sim.ph.oEscape.Calc_Escape_Neutron();
}
void AM3::set_escape_fraction_pions(double frac){
	rp.escape_fraction_pions=frac;
	sim.ph.oEscape.Calc_Escape_Pipm();
}
void AM3::set_escape_fraction_muons(double frac){
	rp.escape_fraction_muons=frac;
	sim.ph.oEscape.Calc_Escape_Mu();
}
void AM3::set_escape_fraction_neutrinos(double frac){
	rp.escape_fraction_neutrinos=frac;
	sim.ph.oEscape.Calc_Escape_Nu();
}
void AM3::set_solver_time_step(double t){rp.dt=t;}

void AM3::set_powerlaw_injection_parameters_electrons(double volume,
										 double luminosity, 
										 double emin,
										 double ebreak,
										 double emax,
										 double index,
										 double index_above_break,
										 double cutoff_steepness) {
	// Update parameters in RunParams class
	rp.powerlaw_injection_electrons_volume = volume;
	rp.powerlaw_injection_electrons_luminosity = luminosity;
	rp.powerlaw_injection_electrons_emin = emin;
	rp.powerlaw_injection_electrons_ebreak = ebreak;
	rp.powerlaw_injection_electrons_emax = emax;
	rp.powerlaw_injection_electrons_index = index;
	rp.powerlaw_injection_electrons_index_above_break = index_above_break;
	rp.powerlaw_injection_electrons_cutoff_steepness = cutoff_steepness;
	
	// Implement injection rates based on power-law parameters
	sim.ph.oInj.Calc_IN_Electron_powerlaw();
	

}
void AM3::set_powerlaw_injection_parameters_protons(double volume,
									   double luminosity, 
									   double emin,
									   double ebreak,
									   double emax,
									   double index,
									   double index_above_break,
									   double cutoff_steepness) {
	// Update parameters in RunParams class
	rp.powerlaw_injection_protons_volume = volume;
	rp.powerlaw_injection_protons_luminosity = luminosity;
	rp.powerlaw_injection_protons_emin = emin;
	rp.powerlaw_injection_protons_ebreak = ebreak;
	rp.powerlaw_injection_protons_emax = emax;
	rp.powerlaw_injection_protons_index = index;
	rp.powerlaw_injection_protons_index_above_break = index_above_break;
	rp.powerlaw_injection_protons_cutoff_steepness = cutoff_steepness;

	// Implement injection rates based on power-law parameters
	sim.ph.oInj.Calc_IN_Proton_powerlaw();
}
void AM3::set_escape_fraction_charged_particles(double frac) {
	rp.escape_fraction_pairs = frac;
	rp.escape_fraction_protons = frac;
	rp.escape_fraction_pions = frac;
	rp.escape_fraction_muons = frac;
	sim.ph.oEscape.Calc_Escape_Proton();
	sim.ph.oEscape.Calc_Escape_Pipm();
	sim.ph.oEscape.Calc_Escape_Mu();
	sim.ph.oEscape.Calc_Escape_Lep();

}
void AM3::set_escape_fraction_neutral_particles(double frac) {
	rp.escape_fraction_photons = frac;
	rp.escape_fraction_neutrons = frac;
	rp.escape_fraction_neutrinos = frac;
	sim.ph.oEscape.Calc_Escape_Neutron();
	sim.ph.oEscape.Calc_Escape_Nu();
	sim.ph.oEscape.Calc_Escape_Phot();

}

void AM3::set_electron_accel_factor(double eta)
{
	rp.electron_accel_factor_for_emax_estimate = eta;
}

void AM3::set_proton_accel_factor(double eta)
{
	rp.proton_accel_factor_for_emax_estimate = eta;
}


// #############################################################################
// #############################################################################
// functions related to the energy grids
// #############################################################################
// #############################################################################

// energy grid leptons
vector<double> AM3::get_egrid_lep()
{ 
	vector<double> res = dat.egrid_lep;
	for(int i=0; i< dat.nbins_lep; i++)
		res[i] *= mec2_erg*erg2eV;
	return res; 
}
// energy grid photons
vector<double> AM3::get_egrid_photons()
{
	vector<double> res = dat.egrid_pho;
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] *= mec2_erg * erg2eV;
	return res; 
}

// energy grid hadronic
vector<double> AM3::get_egrid_had()
{
	vector<double> res = dat.egrid_had;
	for(int i =0; i< dat.nbins_had; i++)
		res[i] *= 1e9;
	return res; 
}

// energy grid neutrinos
vector<double> AM3::get_egrid_neutrinos()
{
	vector<double> res = dat.egrid_nu;
	for (int i = 0; i < dat.nbins_nu; i++)
		res[i] *= 1e9;
	return res; 
}


int AM3::get_grid_size_lep()
{
	return dat.nbins_lep;
}
int AM3::get_grid_size_photons()
{
	return dat.nbins_pho;
}
int AM3::get_grid_size_had()
{
	return dat.nbins_had;
}

int AM3::get_grid_size_neutrinos()
{
	return dat.nbins_nu;
}

int AM3::eV_to_lep_grid_index(double E_eV){
	return dat.eV_to_lep_grid_index(E_eV);}

int AM3::eV_to_photon_grid_index(double E_eV){
	return dat.eV_to_photon_grid_index(E_eV);}

int AM3::eV_to_had_grid_index(double E_eV){
	return dat.eV_to_had_grid_index(E_eV);}

int AM3::eV_to_neutrino_grid_index(double E_eV){
	return dat.eV_to_neutrino_grid_index(E_eV);}


double AM3::get_log_energy_spacing()
{
	return dat.dlnE;
}

void AM3::update_energy_grid(
	double Egamma_min_eV, double Enu_min_eV, double E_max_eV)
{
	// keep energies of optimisations if possible
	double mec2_eV = 0.51099895e6;
	double opt_E_ic_ph_in_max = max(min(dat.egrid_pho[sim.optimize_compton_target_emax]*mec2_eV, E_max_eV), Egamma_min_eV);
	double opt_E_ic_ph_out_min = max(min(dat.egrid_pho[sim.optimize_compton_emission_emin]*mec2_eV, E_max_eV), Egamma_min_eV);
	double opt_E_bh_pr_in_min = max(min(dat.egrid_had[sim.optimize_bethe_heitler_incoming_protons_min]*1e9, E_max_eV), 2e9);
	double opt_E_bh_ph_in_max = max(min(dat.egrid_pho[sim.optimize_bethe_heitler_target_photon_max]*mec2_eV, E_max_eV), Egamma_min_eV);
	double opt_E_pg_ph_in_max = max(min(dat.egrid_pho[sim.optimize_photopion_target_photon_max]*mec2_eV, E_max_eV), Egamma_min_eV);

	dat.update_energy_grid_parameters(Egamma_min_eV, Enu_min_eV, E_max_eV);
	// resize + fill energy grids
	dat.update_energy_grids();
	// resize particle arrays
	// dat.resize_particle_arrays();
	// fill particle with zeros
	sim.clear_particle_densities();
	// reset optimisation schemes to similar earlier values
	set_optimize_compton_target_emax(opt_E_ic_ph_in_max);
	set_optimize_compton_emission_emin(opt_E_ic_ph_out_min);
	set_optimize_bethe_heitler_incoming_protons_min(opt_E_bh_pr_in_min);
	set_optimize_bethe_heitler_target_photon_max(opt_E_bh_ph_in_max);
	set_optimize_photopion_target_photon_max(opt_E_pg_ph_in_max);
}



// #############################################################################
// #############################################################################
// functions to get/set the current particles densities
// #############################################################################
// #############################################################################

// ########################## particle density - getters #######################
// protons
vector<double> AM3::get_protons(){
	return dat.protons;}
// neutrons
vector<double> AM3::get_neutrons(){
	return dat.neutrons;}

// pions
vector<double> AM3::get_pions()
{
	vector<double> res = dat.pion_plus;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.pion_minus[i];
	return res;
}
vector<double> AM3::get_pion_plus(){
	return dat.pion_plus;}

vector<double> AM3::get_pion_minus()
{
	return dat.pion_minus;
}

vector<double> AM3::get_pions_photopion(){
	vector<double> res = dat.pion_plus_pg;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.pion_minus_pg[i];
	return res;}

vector<double> AM3::get_pion_plus_photopion(){
	return dat.pion_plus_pg;}

vector<double> AM3::get_pion_minus_photopion(){
	return dat.pion_minus_pg;}

vector<double> AM3::get_pions_proton_proton(){
	vector<double> res = dat.pion_plus_pp;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.pion_minus_pp[i];
	return res;}

vector<double> AM3::get_pion_plus_proton_proton(){
	return dat.pion_plus_pp;}

vector<double> AM3::get_pion_minus_proton_proton(){
	return dat.pion_minus_pp;}



// muons
vector<double> AM3::get_mu_minus_left()
{
	return dat.muon_minus_left;
}

vector<double> AM3::get_mu_minus_right()
{
	return dat.muon_minus_right;
}

vector<double> AM3::get_mu_plus_left()
{
	return dat.muon_plus_left;
}

vector<double> AM3::get_mu_plus_right()
{
	return dat.muon_plus_right;
}

vector<double> AM3::get_muons()
{
	vector<double> res = dat.muon_minus_left;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.muon_minus_right[i]+dat.muon_plus_left[i] + dat.muon_plus_right[i];
	return res;
}

vector<double> AM3::get_mu_minus_left_photopion()
{
	return dat.muon_minus_left_pg;
}

vector<double> AM3::get_mu_minus_right_photopion()
{
	return dat.muon_minus_right_pg;
}

vector<double> AM3::get_mu_plus_left_photopion()
{
	return dat.muon_plus_left_pg;
}

vector<double> AM3::get_mu_plus_right_photopion()
{
	return dat.muon_plus_right_pg;
}

vector<double> AM3::get_muons_photopion()
{
	vector<double> res = dat.muon_minus_left_pg;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.muon_minus_right_pg[i]+dat.muon_plus_left_pg[i] + dat.muon_plus_right_pg[i];
	return res;
}

vector<double> AM3::get_mu_minus_left_proton_proton()
{
	return dat.muon_minus_left_pp;
}

vector<double> AM3::get_mu_minus_right_proton_proton()
{
	return dat.muon_minus_right_pp;
}

vector<double> AM3::get_mu_plus_left_proton_proton()
{
	return dat.muon_plus_left_pp;
}

vector<double> AM3::get_mu_plus_right_proton_proton()
{
	return dat.muon_plus_right_pp;
}

vector<double> AM3::get_muons_proton_proton()
{
	vector<double> res = dat.muon_minus_left_pp;
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] += dat.muon_minus_right_pp[i]+dat.muon_plus_left_pp[i] + dat.muon_plus_right_pp[i];
	return res;
}

// neutrinos

vector<double> AM3::get_electron_neutrinos()
{
	return dat.neutrino_el;
}
vector<double> AM3::get_electron_anti_neutrinos()
{
	return dat.neutrino_el_anti;
}
vector<double> AM3::get_muon_neutrinos()
{
	return dat.neutrino_mu;
}
vector<double> AM3::get_muon_anti_neutrinos()
{
	return dat.neutrino_mu_anti;
}
vector<double> AM3::get_neutrinos()
{
	vector<double> res = dat.neutrino_el;
	for (int i = 0; i < dat.nbins_nu; i++)
		res[i] += dat.neutrino_el_anti[i] + dat.neutrino_mu[i] + dat.neutrino_mu_anti[i];
	return res;
}
// photopion neutrinos
vector<double> AM3::get_electron_neutrinos_photopion()
{
	return dat.neutrino_el_pg;
}
vector<double> AM3::get_electron_anti_neutrinos_photopion()
{
	return dat.neutrino_el_anti_pg;
}
vector<double> AM3::get_muon_neutrinos_photopion()
{
	return dat.neutrino_mu_pg;
}
vector<double> AM3::get_muon_anti_neutrinos_photopion()
{
	return dat.neutrino_mu_anti_pg;
}
vector<double> AM3::get_neutrinos_photopion()
{
	vector<double> res = dat.neutrino_el_pg;
	for (int i = 0; i < dat.nbins_nu; i++)
		res[i] += dat.neutrino_el_anti_pg[i] + dat.neutrino_mu_pg[i] + dat.neutrino_mu_anti_pg[i];
	return res;
}
// proton proton neutrinos
vector<double> AM3::get_electron_neutrinos_proton_proton()
{
	return dat.neutrino_el_pp;
}
vector<double> AM3::get_electron_anti_neutrinos_proton_proton()
{
	return dat.neutrino_el_anti_pp;
}
vector<double> AM3::get_muon_neutrinos_proton_proton()
{
	return dat.neutrino_mu_pp;
}
vector<double> AM3::get_muon_anti_neutrinos_proton_proton()
{
	return dat.neutrino_mu_anti_pp;
}
vector<double> AM3::get_neutrinos_proton_proton()
{
	vector<double> res = dat.neutrino_el_pp;
	for (int i = 0; i < dat.nbins_nu; i++)
		res[i] += dat.neutrino_el_anti_pp[i] + dat.neutrino_mu_pp[i] + dat.neutrino_mu_anti_pp[i];
	return res;
}

// electron
vector<double> AM3::get_electrons() 
{
	vector<double> res = dat.electrons;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}
// positron
vector<double> AM3::get_positrons() 
{
	vector<double> res = dat.positrons;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}
// electron + positron
vector<double> AM3::get_pairs() 
{
	vector<double> res = dat.pairs;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

// components
vector<double> AM3::get_pairs_injected() 
{
	vector<double> res = dat.pairs_in;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_pairs_annihilation() 
{
	vector<double> res = dat.pairs_pair;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_pairs_bethe_heitler() 
{
	vector<double> res = dat.pairs_bh;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_pairs_photopion() 
{
	vector<double> res = dat.pairs_pg;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_pairs_proton_proton()
{
	vector<double> res = dat.pairs_pp;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

// photons

vector<double> AM3::get_photons() 
{
	vector<double> res = dat.photons;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_except_injected() 
{
	vector<double> res = dat.photons_except_injected;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}
// components
// injected electrons photons
vector<double> AM3::get_photons_injected_electrons_syn() 
{
	vector<double> res = dat.photons_insy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_injected_electrons_compton() 
{
	vector<double> res = dat.photons_inic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_injected_electrons_syn_compton() 
{
	vector<double> res = dat.photons_insy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_inic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}

// pair electrons photons
vector<double> AM3::get_photons_annihilation_pairs_syn() 
{
	vector<double> res = dat.photons_pairsy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_annihilation_pairs_compton() 
{
	vector<double> res = dat.photons_pairic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_annihilation_pairs_syn_compton() 
{
	vector<double> res = dat.photons_pairsy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_pairic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}


// BH electrons photons
vector<double> AM3::get_photons_bethe_heitler_pairs_syn() 
{
	vector<double> res = dat.photons_bhsy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_bethe_heitler_pairs_compton() 
{
	vector<double> res = dat.photons_bhic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_bethe_heitler_pairs_syn_compton() 
{
	vector<double> res = dat.photons_bhsy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_bhic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}


// pg electrons photons
vector<double> AM3::get_photons_photo_pion_pairs_syn() 
{
	vector<double> res = dat.photons_pgsy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_photo_pion_pairs_compton() 
{
	vector<double> res = dat.photons_pgic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_photo_pion_pairs_syn_compton() 
{
	vector<double> res = dat.photons_pgsy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_pgic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}

// pp electrons photons
vector<double> AM3::get_photons_proton_proton_pairs_syn() 
{
	vector<double> res = dat.photons_ppsy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_proton_proton_pairs_compton() 
{
	vector<double> res = dat.photons_ppic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_proton_proton_pairs_syn_compton() 
{
	vector<double> res = dat.photons_ppsy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_ppic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}


// protons photons
vector<double> AM3::get_photons_protons_syn() 
{
	vector<double> res = dat.photons_psy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_protons_compton() 
{
	vector<double> res = dat.photons_pic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_protons_syn_compton() 
{
	vector<double> res = dat.photons_psy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_pic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}


// pion photons
vector<double> AM3::get_photons_pions_syn() 
{
	vector<double> res = dat.photons_pisy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_pions_compton() 
{
	vector<double> res = dat.photons_piic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_pions_syn_compton() 
{
	vector<double> res = dat.photons_pisy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_piic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}


// muon photons 
vector<double> AM3::get_photons_muons_syn() 
{
	vector<double> res = dat.photons_musy;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_muons_compton() 
{
	vector<double> res = dat.photons_muic;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_muons_syn_compton() 
{
	vector<double> res = dat.photons_musy;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_muic[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}

// pi0 photons

vector<double> AM3::get_photons_pi0_decay() 
{
	vector<double> res = dat.photons_pi0_pg;
	for (int i = 0; i < dat.nbins_pho; i++)
	{
		res[i] += dat.photons_pi0_pp[i];
		res[i] *= n_SSC_CGS;
	}
	return res;
}

vector<double> AM3::get_photons_pi0_decay_photopion() 
{
	vector<double> res = dat.photons_pi0_pg;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

vector<double> AM3::get_photons_pi0_decay_proton_proton() 
{
	vector<double> res = dat.photons_pi0_pp;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= n_SSC_CGS;
	return res;
}

// ########################## particle density - setters #######################
// #############################################################################

void AM3::set_current_densities_protons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.protons[i] = InputArray[i];
}
void AM3::set_current_densities_neutrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.neutrons[i] = InputArray[i];
}
// pions
void AM3::set_current_densities_pion_plus(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.pion_plus[i] = InputArray[i];
}
void AM3::set_current_densities_pion_minus(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.pion_minus[i] = InputArray[i];
}

// muons
void AM3::set_current_densities_mu_minus_left(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.muon_minus_left[i] = InputArray[i];
}
void AM3::set_current_densities_mu_plus_left(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.muon_plus_left[i] = InputArray[i];
}
void AM3::set_current_densities_mu_minus_right(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.muon_minus_right[i] = InputArray[i];
}
void AM3::set_current_densities_mu_plus_right(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		dat.muon_plus_right[i] = InputArray[i];
}
// neutrinos
void AM3::set_current_densities_electron_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		dat.neutrino_el[i] = InputArray[i];
}
void AM3::set_current_densities_electron_anti_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		dat.neutrino_el_anti[i] = InputArray[i];
}
void AM3::set_current_densities_muon_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		dat.neutrino_mu[i] = InputArray[i];
}
void AM3::set_current_densities_muon_anti_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		dat.neutrino_mu_anti[i] = InputArray[i];
}
// electron / positron / photon
void AM3::set_current_densities_electrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		dat.electrons[i] = InputArray[i] / n_SSC_CGS;
}
void AM3::set_current_densities_positrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		dat.positrons[i] = InputArray[i] / n_SSC_CGS;
}
void AM3::set_current_densities_pairs(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		dat.pairs[i] = InputArray[i] / n_SSC_CGS;
}
void AM3::set_current_densities_photons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_pho; i++)
		dat.photons[i] = InputArray[i] / n_SSC_CGS;
}


// ###################### AM3-external injection - getters #####################
// #############################################################################
// #############################################################################
// #############################################################################
vector<double> AM3::get_injection_rate_protons()
{
	return sim.ph.oInj.inj_proton;
}
vector<double> AM3::get_injection_rate_neutrons()
{
	return sim.ph.oInj.inj_neutron;
}
// pions
vector<double> AM3::get_injection_rate_pion_plus()
{
	return sim.ph.oInj.inj_piplus;
}
vector<double> AM3::get_injection_rate_pion_minus()
{
	return sim.ph.oInj.inj_piminus;
}
vector<double> AM3::get_injection_rate_pi0()
{
	return sim.ph.oInj.inj_pi0;
}
// muons
vector<double> AM3::get_injection_rate_mu_minus_left()
{
	return sim.ph.oInj.inj_muminusleft;
}
vector<double> AM3::get_injection_rate_mu_plus_left()
{
	return sim.ph.oInj.inj_muplusleft;
}
vector<double> AM3::get_injection_rate_mu_minus_right()
{
	return sim.ph.oInj.inj_muminusright;
}
vector<double> AM3::get_injection_rate_mu_plus_right()
{
	return sim.ph.oInj.inj_muplusright;
}
// neutrinos
vector<double> AM3::get_injection_rate_electron_neutrinos()
{
	return sim.ph.oInj.inj_nue;
}
vector<double> AM3::get_injection_rate_electron_anti_neutrinos()
{
	return sim.ph.oInj.inj_antinue;
}
vector<double> AM3::get_injection_rate_muon_neutrinos()
{
	return sim.ph.oInj.inj_numu;
}
vector<double> AM3::get_injection_rate_muon_anti_neutrinos()
{
	return sim.ph.oInj.inj_antinumu;
}
// electrons/positrons/photons
vector<double> AM3::get_injection_rate_electrons()
{
	vector<double> res = sim.ph.oInj.inj_electron;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= Rate_SSC_CGS;
	return res;
}
vector<double> AM3::get_injection_rate_positrons()
{
	vector<double> res = sim.ph.oInj.inj_positron;
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] *= Rate_SSC_CGS;
	return res;
}
vector<double> AM3::get_injection_rate_photons()
{
	vector<double> res = sim.ph.oInj.inj_photon;
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] *= Rate_SSC_CGS;
	return res;
}

// ###################### AM3-external injection - setters #####################
// #############################################################################
// #############################################################################
// #############################################################################
void AM3::set_injection_rate_protons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_proton[i] = InputArray[i];
}

void AM3::set_injection_rate_neutrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_neutron[i] = InputArray[i];
}
// pions
void AM3::set_injection_rate_pion_plus(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_piplus[i] = InputArray[i];
}
void AM3::set_injection_rate_pion_minus(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_piminus[i] = InputArray[i];
}
void AM3::set_injection_rate_pi0(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_pi0[i] = InputArray[i];
}
// muons
void AM3::set_injection_rate_mu_minus_left(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_muminusleft[i] = InputArray[i];
}
void AM3::set_injection_rate_mu_plus_left(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_muplusleft[i] = InputArray[i];
}
void AM3::set_injection_rate_mu_minus_right(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_muminusright[i] = InputArray[i];
}
void AM3::set_injection_rate_mu_plus_right(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oInj.inj_muplusright[i] = InputArray[i];
}
// neutrinos
void AM3::set_injection_rate_electron_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oInj.inj_nue[i] = InputArray[i];
}
void AM3::set_injection_rate_electron_anti_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oInj.inj_antinue[i] = InputArray[i];
}
void AM3::set_injection_rate_muon_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oInj.inj_numu[i] = InputArray[i];
}
void AM3::set_injection_rate_muon_anti_neutrinos(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oInj.inj_antinumu[i] = InputArray[i];
}
// electron positrons photons
void AM3::set_injection_rate_electrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		sim.ph.oInj.inj_electron[i] = InputArray[i] / Rate_SSC_CGS;
}
void AM3::set_injection_rate_positrons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		sim.ph.oInj.inj_positron[i] = InputArray[i] / Rate_SSC_CGS;
}
void AM3::set_injection_rate_photons(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_pho; i++)
		sim.ph.oInj.inj_photon[i] = InputArray[i] / Rate_SSC_CGS;
}


// ###################### AM3-escape arrays - setters ##########################
// #############################################################################
// #############################################################################
// #############################################################################
void AM3::set_t_proton_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oEscape.afescPRO[i] = 1/InputArray[i];
}

void AM3::set_t_neutron_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oEscape.afescNTR[i] = 1/InputArray[i];
}
// pions
void AM3::set_t_pion_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oEscape.afescPipm[i] = 1/InputArray[i];
}
// muons
void AM3::set_t_muon_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oEscape.afescMu[i] = 1/InputArray[i];
}
// neutrinos
void AM3::set_t_neutrino_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oEscape.afescNU[i] = 1/InputArray[i];
}
// electrons positrons photons
void AM3::set_t_pair_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		sim.ph.oEscape.afescE[i] = T_SSC_CGS /InputArray[i];
}
void AM3::set_t_photon_escape(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_pho; i++)
		sim.ph.oEscape.afescG[i] = T_SSC_CGS / InputArray[i];
}


// ###################### AM3-extra cooling arrays - setters ###################
// #############################################################################
// #############################################################################
// #############################################################################
void AM3::set_t_proton_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oExtraCool.AExtraCoolPRO[i] = -1/InputArray[i];
}

void AM3::set_t_neutron_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oExtraCool.AExtraCoolNTR[i] = -1/InputArray[i];
}
// pions
void AM3::set_t_pion_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oExtraCool.AExtraCoolPipm[i] = -1/InputArray[i];
}
// muons
void AM3::set_t_muon_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_had; i++)
		sim.ph.oExtraCool.AExtraCoolMu[i] = -1/InputArray[i];
}
// neutrinos
void AM3::set_t_neutrino_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_nu; i++)
		sim.ph.oExtraCool.AExtraCoolNU[i] = -1/InputArray[i];
}
// electrons positrons photons
void AM3::set_t_pair_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_lep; i++)
		sim.ph.oExtraCool.AExtraCoolE[i] = -T_SSC_CGS /InputArray[i];
}
void AM3::set_t_photon_extra_cooling(vector<double> InputArray)
{
	for (int i = 0; i < dat.nbins_pho; i++)
		sim.ph.oExtraCool.AExtraCoolG[i] = -T_SSC_CGS / InputArray[i];
}



// #############################################################################
// #############################################################################
// functions to read out the time scales
// #############################################################################
// #############################################################################

vector<double> AM3::get_t_proton_syn()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_proton->Asy[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_proton_compton()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_proton->Aic[i] + 1e-200);
	return res;
}


vector<double> AM3::get_t_proton_acceleration()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oAcc.AAChadBohm(i) + 1e-200);
	return res;
}

vector<double> AM3::get_t_proton_adiabatic()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExpansion.AAdiHad() + 1e-200);
	return res;
}

vector<double> AM3::get_t_proton_escape()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oEscape.afescPRO[i] + 1e-200);
	return res;
}

vector<double> AM3::get_t_proton_bethe_heitler()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oBH.ABHHadP(i) + 1e-200);
	return res;
}

vector<double> AM3::get_t_proton_photopion()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oPhotoPion.afPG_PRO(i) + 1e-200);
	return res;
}

vector<double> AM3::get_t_proton_proton_proton() 
{ 
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++){
		res[i] = 1 / (-sim.ph.oProtonProton.APP_PRO(i) + 1e-200);
	} 
	return res;
}
vector<double> AM3::get_t_proton_extra_cooling()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExtraCool.AExtraCoolPRO[i] + 1e-200);
	return res;
}


vector<double> AM3::get_t_neutron_escape()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oEscape.afescNTR[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_neutron_extra_cooling()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExtraCool.AExtraCoolNTR[i] + 1e-200);
	return res;
}


vector<double> AM3::get_t_pion_syn()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_Pip->Asy[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_pion_compton()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_Pip->Aic[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_pion_escape()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oEscape.afescPipm[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_pion_decay()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.SA_Pip->alpha_decay[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_pion_extra_cooling()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExtraCool.AExtraCoolPipm[i] + 1e-200);
	return res;
}

vector<double> AM3::get_t_muon_syn()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_MmL->Asy[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_muon_compton()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.SA_MmL->Aic[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_muon_escape()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oEscape.afescMu[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_muon_decay()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.SA_MmL->alpha_decay[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_muon_extra_cooling()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExtraCool.AExtraCoolMu[i] + 1e-200);
	return res;
}


vector<double> AM3::get_t_neutrino_escape()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (sim.ph.oEscape.afescNU[i] + 1e-200);
	return res;
}
vector<double> AM3::get_t_neutrino_extra_cooling()
{
	vector<double> res(dat.nbins_had, 0.);
	for (int i = 0; i < dat.nbins_had; i++)
		res[i] = 1 / (-sim.ph.oExtraCool.AExtraCoolNU[i] + 1e-200);
	return res;
}


vector<double> AM3::get_t_pair_syn() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		if(sim.process_merge_positrons_into_electrons)
			res[i] = T_SSC_CGS / (-sim.SA_ep->Asy[i] + 1e-200);
		else
			res[i] = T_SSC_CGS / (-sim.SA_e->Asy[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_compton() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for (int i = 0; i < dat.nbins_lep; i++)
		if(sim.process_merge_positrons_into_electrons)
			res[i] = T_SSC_CGS / (-sim.SA_ep->Aic[i] + 1e-200);
		else
			res[i] = T_SSC_CGS / (-sim.SA_e->Aic[i] + 1e-200);
	return res; 
}

vector<double> AM3::get_t_pair_acceleration() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] = T_SSC_CGS / (sim.ph.oAcc.AAClepBohm(i) + 1e-200);
	return res; 
}

vector<double> AM3::get_t_pair_adiabatic() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] = T_SSC_CGS / (-sim.ph.oExpansion.AAdiLep() + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_escape() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] = T_SSC_CGS / (sim.ph.oEscape.afescE[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_extra_cooling() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for (int i = 0; i < dat.nbins_lep; i++)
		res[i] = T_SSC_CGS / (-sim.ph.oExtraCool.AExtraCoolE[i] + 1e-200);
	return res; 
}


vector<double> AM3::get_t_pair_emission_from_annihilation() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		res[i] = T_SSC_CGS * (dat.electrons[i] + 1e-100) / (sim.qepair[i] + 1e-200);
	return res; 
}

vector<double> AM3::get_t_pair_emission_from_injection() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		res[i] = T_SSC_CGS * (dat.electrons[i] + 1e-100) / (sim.qein[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_emission_from_bethe_heitler() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		res[i] = T_SSC_CGS * (dat.electrons[i] + 1e-100) / (sim.qebh[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_emission_from_photopion() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		res[i] = T_SSC_CGS * (dat.electrons[i] + 1e-100) / (sim.qepg[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_pair_emission_from_proton_proton() 
{ 
	vector<double> res(dat.nbins_lep, 0.);
	for(int i =0; i< dat.nbins_lep; i++)
		res[i] = T_SSC_CGS * (dat.electrons[i] + 1e-100) / (sim.qepp[i] + 1e-200);
	return res; 
}

// photons
vector<double> AM3::get_t_photon_ssa() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS / (sim.ph.oSyn.afsyG[i] + 1e-200);
	return res; 
}

vector<double> AM3::get_t_photon_compton() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS / (sim.ph.oComp.aficG(i) + 1e-200);
	return res; 
}

vector<double> AM3::get_t_photon_escape() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS / (sim.ph.oEscape.afescG[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_photon_extra_cooling() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS / (-sim.ph.oExtraCool.AExtraCoolG[i] + 1e-200);
	return res; 
}


vector<double> AM3::get_t_photon_annihilation() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS / (sim.ph.oPair.afpairG(i) + 1e-200);
	return res; 
}

vector<double> AM3::get_t_photon_photopion() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = 1 / (sim.ph.oPhotoPion.afPG_Rad(i) + 1e-200);
	return res; 
}
vector<double> AM3::get_t_photon_emission_from_syn() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS * (dat.photons[i]) / (
			sim.process_electron_syn * sim.process_electron_syn_emission * sim.qgma_sy[i] + 
			sim.process_proton_syn * sim.process_proton_syn_emission * sim.qgma_psy[i] + 
			sim.process_pion_syn * sim.process_pion_syn_emission * sim.qgma_pisy[i] + 
			sim.process_muon_syn * sim.process_muon_syn_emission * sim.qgma_musy[i] + 1e-200);
	return res; 
}
vector<double> AM3::get_t_photon_emission_from_ic() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for (int i = 0; i < dat.nbins_pho; i++)
		res[i] = T_SSC_CGS * (dat.photons[i]) / (
			sim.process_electron_compton * sim.process_electron_compton_emission * sim.qgma_ic[i] + 
			sim.process_proton_compton * sim.process_proton_compton_emission * sim.qgma_pic[i] + 
			sim.process_pion_compton * sim.process_pion_compton_emission * sim.qgma_piic[i] + 
			sim.process_muon_compton * sim.process_muon_compton_emission * sim.qgma_muic[i] + 1e-200);
	return res; 
}

vector<double> AM3::get_t_photon_emission_from_pi0() 
{ 
	vector<double> res(dat.nbins_pho, 0.);
	for(int i =0; i< dat.nbins_pho; i++)
		res[i] = T_SSC_CGS * (dat.photons[i]) / (
			sim.process_pion_decay * (sim.qgma_pi0_pg[i] + sim.qgma_pi0_pp[i]) + 1e-200);
	return res; 
}

void AM3::estimate_max_electron_energy(){
	sim.estimate_maximum_lepton_energy();}

void AM3::estimate_max_proton_energy(){
	sim.estimate_maximum_proton_energy();}

double AM3::get_estimated_electron_emax(){
	return rp.estimated_electron_emax;}

double AM3::get_estimated_proton_emax(){
	return rp.estimated_proton_emax;}


// #############################################################################
// #############################################################################
// functions to profile the speed of the AM3 calculation
// #############################################################################
// #############################################################################


bool AM3::get_profile_timing()
{
	return sim.profile_timing;
}

void AM3::set_profile_timing(bool new_value)
{
	sim.profile_timing = new_value;
}

vector<double> AM3::get_profiled_times()
{
	vector<double> profiled_times(36, 0.0);
	for(int i=0; i<36; i++)
	{
		profiled_times[i] = sim.timing[i];
	}
	return profiled_times;
}
vector<string> AM3::get_profiled_time_labels()
{
	vector<string> labels(36, "");
	labels[0] = "photons -> had. grid";
	labels[1] = "calc. coeff. proton/neutron";
	labels[2] = "pass coeff. proton";
	labels[3] = "evolve proton";
	labels[4] = "pass coeff. neutron";
	labels[5] = "evolve neutron";
	labels[6] = "calc. coeff. pion";
	labels[7] = "pass coeff. pion";
	labels[8] = "evolve pion";
	labels[9] = "calc. coeff. muon";
	labels[10] = "pass coeff. muon";
	labels[11] = "evolve muon";
	labels[12] = "calc. coeff. neutrino";
	labels[13] = "pass coeff. neutrino";
	labels[14] = "evolve neutrino";
	labels[15] = "calc. coeff. pairs";
	labels[16] = "pass coeff. pairs";
	labels[17] = "evolve pairs";
	labels[18] = "calc. coeff. photon";
	labels[19] = "pass coeff. photon";
	labels[20] = "evolve photon";
	labels[21] = "photon coeff: injection";
	labels[22] = "photon coeff: pair syn. em.";
	labels[23] = "photon coeff: pair syn. abs.";
	labels[24] = "photon coeff: pair compton em.";
	labels[25] = "photon coeff: pair compton abs.";
	labels[26] = "photon coeff: pair annihil.";
	labels[27] = "photon coeff: photo-pion loss";
	labels[28] = "photon coeff: proton syn. em.";
	labels[29] = "photon coeff: proton compton em.";
	labels[30] = "photon coeff: pion syn. em.";
	labels[31] = "photon coeff: pion compton em.";
	labels[32] = "photon coeff: muon syn. em.";
	labels[33] = "photon coeff: muon compton em.";
	labels[34] = "photon coeff: pi0 decay";
	labels[35] = "photon coeff: escape";
	return labels;
}