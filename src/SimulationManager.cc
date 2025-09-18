// This file contains implementations of classes declared in
// AM3/SimulationManager.h. These are related to the core run control and
// handling of computations.

#include "AM3/SimulationManager.h"
#include "AM3/PhysicsHandler.h"
#include "AM3/math.h"
#include "AM3/consts.h"
//#include "AM3/util.h"

#include "gsl/gsl_linalg.h"
#include <cmath>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <list>
#include <chrono>
using std::chrono::steady_clock;
using std::chrono::duration_cast;
using std::chrono::duration;
using std::chrono::nanoseconds;

using std::cout;
using std::endl;
using std::vector;

SimulationManager::SimulationManager(RunParams &rp, AM3Arrays &dat)
	: rp(rp), dat(dat), ph(rp, dat)
{

	// solver switches (for all species)
	// solver threshold for matrix / analytic
	solver_threshold_matrix = 10;
	// solver threshold for neglecting cooling term
	solver_threshold_cool_dom = 1e-2;
	// solver threshold for neglecting escape term
	solver_threshold_esc_dom = 1e-2;
	// simpler version for q term in semianalytical version for next step
	solver_simpleqintegration = 0;
	
	// change rp.powerlaw_injection_electrons_emax and rp.powerlaw_injection_protons_emax from cooling vs acceleration
	estimate_max_energies = 0;

	process_parse_sed = 1;
	process_hadronic = 1;
	process_merge_positrons_into_electrons = 0;

	// Escape - Note: escape timescale must be defined separately using io.set_escape_timescale!
	process_escape = 1;
	// Expansion - Note: expansion timescale must be defined separately using io.set_escape_timescale!
	process_expansion = 0;
	// Adiabatic cooling of charged particles - Note: relies on the same expansion timescale!
	process_adiabatic_cooling = 0;
	// Synchrotron
	process_electron_syn = 1;
	process_electron_syn_emission = 1;
	process_electron_syn_cooling = 1;
	process_quantum_syn = 0;
	process_quantum_syn_cooling = 0; 
	process_proton_syn = 1; // Proton synchrotron (typically relevant for B-fields >~ 10 G)
	process_proton_syn_emission = 1;
	process_proton_syn_cooling = 1;
	process_muon_syn = 1; // Muon synchrotron (typically relevant for B-fields >> 100 G)
	process_muon_syn_emission = 1;
	process_muon_syn_cooling = 1;
	process_pion_syn = 1; // Pion synchrotron (typically relevant for B-fields >> 100 G)
	process_pion_syn_emission = 1;
	process_pion_syn_cooling = 1;
    process_ssa = 1; // Synchrotron self-absorption
	
	// Inverse Compton
	process_electron_compton = 1;
	process_electron_compton_emission = 1;
	process_electron_compton_cooling = 1;
	process_compton_photon_energy_loss = 1;
	process_proton_compton = 1; // Inverse Compton by protons
	process_proton_compton_emission = 1;
	process_proton_compton_cooling = 1; 
	process_muon_compton = 1; // Inverse Compton by muons
	process_muon_compton_emission = 1;
	process_muon_compton_cooling = 1;
	process_pion_compton = 1; // Inverse Compton by process_pion_compton_cooling
	process_pion_compton_emission = 1;
	process_pion_compton_cooling = 1;
	// Inverse Compton optimization
	optimize_compton_emission_emin = 100; // value from Shans optimisation
	optimize_compton_emission_grid = true; // only false (full grid) or true (half grid) work with interpolation
	optimize_compton_target_emax = 280; // until electron mass
	optimize_compton_target_grid = true; // use every second grid point if true
	
	// Pair production (gamma+gamma -> e- + e+)
	process_annihilation = 1;
	process_annihilation_cooling = 1;
	process_annihilation_emission = 1;
	optimize_annihilation_pair_emission = true;
	annihilation_pair_emission_max_com_energy = 138;
	
	// Bethe-Heitler pair production
	process_bethe_heitler = 1;
	process_bethe_heitler_cooling = 1;
	process_bethe_heitler_emission = 1;
	optimize_bethe_heitler_outgoing_pairs_grid = true;
	optimize_bethe_heitler_incoming_protons_min = 0;
	optimize_bethe_heitler_target_photon_max = 280;

	// Photo-pion production
	process_photopion = 1;
	process_photopion_emission = 1;
	process_photopion_cooling = 1;
	process_photopion_photon_loss = 1;
	optimize_photopion_target_photon_grid = true;
	optimize_photopion_target_photon_max = 280;

	// Proton-proton interactions
	process_pp = 1;
	process_pp_emission = 1;
	process_pp_emission_pi0_into_cascade = 0;
	process_pp_cooling = 1;
	pp_transition_energy_to_delta_approx = 100;
	pp_model_charged_pions = 0;
	pp_model_neutral_pions = 0;

	// Secondary decay 
	process_pion_decay = 1;
	process_muon_decay = 1;

	// Verbosity level
	verbose = 0;
	
	// initialise arrays in SimulationManager
	ReInit_ProtonNeutron();
	ReInit_Pion();
	ReInit_Muon();
	ReInit_Neutrino();
	ReInit_Lep();
	ReInit_Phot();

	
	
	// vector with all photon components
	Vec_all_photon_arrays = {
		dat.photons, // total
		dat.photons_insy, dat.photons_inic, // from injected Leptons
		dat.photons_bhsy, dat.photons_bhic, // Bethe Heitler
		dat.photons_pairsy, dat.photons_pairic, // Gamma Gamma -> e+ e-
		dat.photons_pgsy, dat.photons_pgic, // p Gamma -> pi -> mu -> e
		dat.photons_ppsy, dat.photons_ppic, // p p -> pi -> mu -> e
		dat.photons_pi0_pg, dat.photons_pi0_pp,// p Gamma/p -> pi 0 -> gamma
		dat.photons_psy, dat.photons_pic, // protons
		dat.photons_pisy, dat.photons_piic, // pion radiation
		dat.photons_musy, dat.photons_muic, // muon radiation
		dat.photons_inj}; // externally injected photons
	// vector with all photon source terms
	Vec_all_photon_source_arrays = {
		qgma, 
		qgma_insy, qgma_inic, 
		qgma_bhsy, qgma_bhic,
		qgma_pairsy, qgma_pairic,
		qgma_pgsy, qgma_pgic, 
		qgma_ppsy, qgma_ppic, 
		qgma_pi0_pg, qgma_pi0_pp, 
		qgma_psy, qgma_pic, 
		qgma_pisy, qgma_piic,
		qgma_musy, qgma_muic,
		qgma_inj};
	// vector with only syn. photon source terms
	V_epssy = {
		qgma_sy, qgma_insy, qgma_bhsy, qgma_pairsy, qgma_pgsy, qgma_ppsy};
	// vector with only IC photon source terms
	V_epsic = {		
		qgma_ic, qgma_inic, qgma_bhic, qgma_pairic, qgma_pgic, qgma_ppic};
	// vector with only hadronic photon source terms
	V_eps_H = {
		qgma_pi0_pg, qgma_pi0_pp, // pi0 photons
		qgma_psy, qgma_pic, // photons from protons
		qgma_pisy, qgma_piic, // photons from pions
		qgma_musy, qgma_muic};// photons from muons
	// vector with only external injected photon source terms
	// V_ext_inj = {qgma_inj};


	// vector with all electron components
	V_LepEPs = {
		dat.pairs, dat.pairs_in, dat.pairs_bh, dat.pairs_pair, dat.pairs_pg, 
		dat.pairs_pp};

	Vec_all_proton_neutron = {apro, qpro, Apro, antr, qntr, Antr};
	Vec_all_pion = {
		apip, qpip, Apip, apim, qpim, Apim, qpi0, 
		qpip_pg, qpip_pp, qpip_ext,
        qpim_pg, qpim_pp, qpim_ext,
        qpi0_pg, qpi0_pp, qpi0_ext};
	Vec_all_muon = {
		amu, Amu,qmupl, qmuml, qmupr, qmumr,
		qmupl_pg, qmuml_pg, qmupr_pg, qmumr_pg,
        qmupl_pp, qmuml_pp, qmupr_pp, qmumr_pp,
        qmupl_tot_dec, qmuml_tot_dec, qmupr_tot_dec, qmumr_tot_dec,
        qmupl_ext, qmuml_ext, qmupr_ext, qmumr_ext};
	Vec_all_neutrino = {
		anu, Anu, qnue, qnuea, qnum, qnuma,
		qnue_pg, qnuea_pg, qnum_pg, qnuma_pg,
        qnue_pp, qnuea_pp, qnum_pp, qnuma_pp,
        qnue_tot_dec, qnuea_tot_dec, qnum_tot_dec, qnuma_tot_dec,
        qnue_ext, qnuea_ext, qnum_ext, qnuma_ext};
	Vec_all_pair = {
		ae, Ae, qele, qpos, 
		qein, qebh, qepair, qepg, qepp,
        qpin, qpbh, qppair, qppg, qppp,
        qe_tot_dec, qp_tot_dec,
        qep, qepin, qepbh, qeppair, qeppg, qeppp
	};
	Vec_all_photon = {
		agma, Agma, qgma, qgma1, qgma_save, qgma_inj, agma_pg,
		qgma_sy, qgma_ic,
		qgma_insy, qgma_inic, qgma_bhsy, qgma_bhic,
		qgma_pairsy, qgma_pairic, qgma_pgsy, qgma_pgic,
		qgma_ppsy, qgma_ppic, qgma_pi0, qgma_pi0_pg, qgma_pi0_pp,
		qgma_psy, qgma_pic, qgma_pisy, qgma_piic, qgma_musy, qgma_muic, 
		qgma_had, dat.photons_on_had_grid};

	// Each particle has its own solver system! 
	// Coefficients are fed to matrices, then solver individually treats matrices
	// Pass definitions from global_defs to new solver for initialization

	Initialize_Solver_Algorithms(); 


	step_counter = 0;
	for(int i=0; i<36; i++) timing[i] = 0.;

}

SimulationManager::~SimulationManager()
{
	Delete_Solver_Algorithms();
	// delete ph;
}

void SimulationManager::update_verbosity(bool v)
{
	if (v)
		cout << "updated verbosity to " << v << endl;
	verbose = v;
	ph.oAcc.verbose = v;
	ph.oBH.verbose = v;
	ph.oComp.verbose = v;
	ph.oEscape.verbose = v;
	ph.oExpansion.verbose = v;
	ph.oHadIC.verbose = v;
	ph.oInj.verbose = v;
	ph.oMuonDec.verbose = v;
	ph.oPair.verbose = v;
	ph.oPhotoPion.verbose = v;
	ph.oProtonProton.verbose = v;
	ph.oPionDec.verbose = v;
	ph.oSyn.verbose = v;
	ph.oSynP.verbose = v;
	vector<SolverAlgorithm *> V_solvers = {
		SA_proton, SA_neutron, SA_Pip, SA_Pim, 
		SA_Pip_pg, SA_Pip_pp, SA_Pim_pg, SA_Pim_pp,
		SA_MmL, SA_MpL, SA_MmR, SA_MpR,
		SA_MmL_pg, SA_MpL_pg, SA_MmR_pg, SA_MpR_pg,
		SA_MmL_pp, SA_MpL_pp, SA_MmR_pp, SA_MpR_pp,
		SA_nue, SA_nueA, SA_num, SA_numA,
		SA_nue_pg, SA_nueA_pg, SA_num_pg, SA_numA_pg,
		SA_nue_pp, SA_nueA_pp, SA_num_pp, SA_numA_pp,
		SA_e, SA_p, SA_ep, SA_epin, SA_epbh, SA_eppair, SA_eppg, SA_eppp,
		SA_g, SA_g1, SA_ginsy, SA_ginic, SA_gbhsy, SA_gbhic, SA_gpairsy, SA_gpairic,
		SA_gpgsy, SA_gpgic, SA_gppsy, SA_gppic, SA_gpi0_pg, SA_gpi0_pp, 
		SA_gpsy, SA_gpic, 
		SA_gpisy, SA_gpiic, SA_gmusy, SA_gmuic, SA_ginj
	};
	for (std::vector<SolverAlgorithm*>::size_type i=0; i<V_solvers.size(); i++)
		V_solvers[i]->verbose = v;
}

void SimulationManager::init_kernels(bool verbose = true)
{	
	if (verbose){
		cout << "init. AM3 kernels:" << endl;
		print_process_switches();
		cout << endl;
		rp.Print_Params();
	}

	// electron syn
	ph.oSyn.reinitialize_empty_kernels();
	// electron IC
	int nphotout = int(optimize_compton_emission_grid) + 1;
	int nphotin = int(optimize_compton_target_grid) + 1;
	ph.oComp.reinitialize_empty_kernels(
		true, nphotout, optimize_compton_emission_emin, nphotin,
		optimize_compton_target_emax);
	if(process_electron_compton){
		ph.oComp.initialize_kernels(
			process_electron_compton_emission, process_compton_photon_energy_loss,
			true, nphotout, optimize_compton_emission_emin, nphotin,
			optimize_compton_target_emax);
	}
	// pair production
	ph.oPair.reinitialize_empty_kernels(optimize_annihilation_pair_emission);
	if(process_annihilation)
		ph.oPair.initialize_kernels(
			process_annihilation_cooling, process_annihilation_emission, 
			optimize_annihilation_pair_emission);

	if(process_hadronic)
	{
		// proton/pion/muon syn
		ph.oSynP.reinitialize_empty_kernels();
		// proton/pion/muon IC
		ph.oHadIC.reinitialize_empty_kernels(1, 1, 1);
		ph.oHadIC.initialize_kernels(
			(process_proton_compton && process_proton_compton_emission), 
			(process_pion_compton && process_pion_compton_emission),
			(process_muon_compton && process_muon_compton_emission));
		// Bethe-Heitler kernels
		int n_el_out = int(optimize_bethe_heitler_outgoing_pairs_grid) + 1;
		ph.oBH.reinitialize_empty_kernels(
			true, n_el_out, 
			optimize_bethe_heitler_incoming_protons_min,
			optimize_bethe_heitler_target_photon_max);
		if(process_bethe_heitler)
		{
			ph.oBH.initialize_kernels(
				process_bethe_heitler_emission, process_bethe_heitler_cooling,
				true, n_el_out,
				optimize_bethe_heitler_incoming_protons_min,
				optimize_bethe_heitler_target_photon_max);
		}

		// pi decay
		ph.oPionDec.reinitialize_empty_kernels();
		ph.oPionDec.initialize_kernels();
		// mu decay
		ph.oMuonDec.reinitialize_empty_kernels();
		ph.oMuonDec.initialize_kernels();
		// p-gamma
		int n_ph_in = int(optimize_photopion_target_photon_grid) + 1;
		ph.oPhotoPion.reinitialize_empty_kernels(
			true, n_ph_in,
			optimize_photopion_target_photon_max);
		if(process_photopion)
		{
			ph.oPhotoPion.initialize_kernels(
				process_photopion_emission, process_photopion_cooling, process_photopion_photon_loss,
				true, n_ph_in, optimize_photopion_target_photon_max
			);
		}
		// proton proton
		ph.oProtonProton.reinitialize_empty_kernels();
		if(process_pp)
		{
			ph.oProtonProton.initialize_kernels(process_pp_emission_pi0_into_cascade, pp_transition_energy_to_delta_approx, pp_model_charged_pions, pp_model_neutral_pions);
		}
	}
	Update_Mag_Field(rp.mag_field);

	clear_am3();
}

// const shared pointers don't increase the internal count
void SimulationManager::init_shared_kernels(
	const std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_IC_s_diffG,
	const std::shared_ptr<Eigen::MatrixXd> KER_IC_s_tot,
	const std::shared_ptr<Eigen::MatrixXd> KER_phibarD,
	const std::shared_ptr<std::vector<Eigen::MatrixXd>> KER_RggD1pair,
	const std::shared_ptr<Eigen::VectorXi> KER_outerPP,
	const std::shared_ptr<Eigen::MatrixXi> KER_innerPP,
	const std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_BH_LGen,
	const std::shared_ptr<Eigen::MatrixXd> KER_BH_LOSS,
	const std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_PhotoPion_res_PiGen,
	const std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_PhotoPion_dir_PiGen,
	const std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_PhotoPion_multi_PiGen,
	const std::shared_ptr<Eigen::MatrixXd> KER_FPGapn,
	const std::shared_ptr<Eigen::MatrixXd> KER_FPGara,
	bool verbose = false)
{	
	if (verbose){
		cout << "init. AM3 kernels:" << endl;
		print_process_switches();
		cout << endl;
		rp.Print_Params();
	}
    


	// electron syn
	ph.oSyn.reinitialize_empty_kernels();
	// electron IC
	ph.oComp.voM_KER_IC_s_diffG = voM_KER_IC_s_diffG;
	ph.oComp.KER_IC_s_tot = KER_IC_s_tot;

	// pair production
	ph.oPair.KER_phibarD = KER_phibarD;
	if(process_annihilation && process_annihilation_emission && !optimize_annihilation_pair_emission){
		ph.oPair.KER_RggD1pair = KER_RggD1pair;
		ph.oPair.KER_outerPP = KER_outerPP;
		ph.oPair.KER_innerPP = KER_innerPP;
	}

	if(process_hadronic)
	{
		// proton/pion/muon syn
		ph.oSynP.reinitialize_empty_kernels();
		// proton/pion/muon IC
		ph.oHadIC.reinitialize_empty_kernels(1, 1, 1);
		ph.oHadIC.initialize_kernels(
			(process_proton_compton && process_proton_compton_emission), 
			(process_pion_compton && process_pion_compton_emission),
			(process_muon_compton && process_muon_compton_emission));

		// Bethe-Heitler kernels
		ph.oBH.voM_KER_BH_LGen = voM_KER_BH_LGen;
		ph.oBH.KER_BH_LOSS = KER_BH_LOSS;
		

		// pi decay
		ph.oPionDec.reinitialize_empty_kernels();
		ph.oPionDec.initialize_kernels();
		// mu decay
		ph.oMuonDec.reinitialize_empty_kernels();
		ph.oMuonDec.initialize_kernels();
		// p-gamma
		ph.oPhotoPion.voM_KER_PhotoPion_res_PiGen = voM_KER_PhotoPion_res_PiGen;
		ph.oPhotoPion.voM_KER_PhotoPion_dir_PiGen = voM_KER_PhotoPion_dir_PiGen;
		ph.oPhotoPion.voM_KER_PhotoPion_multi_PiGen = voM_KER_PhotoPion_multi_PiGen;
		ph.oPhotoPion.KER_FPGapn = KER_FPGapn;
		ph.oPhotoPion.KER_FPGara = KER_FPGara;
		// proton proton
		if(process_pp)
		{
			ph.oProtonProton.reinitialize_empty_kernels();
			ph.oProtonProton.initialize_kernels(process_pp_emission_pi0_into_cascade, pp_transition_energy_to_delta_approx, pp_model_charged_pions, pp_model_neutral_pions);
		}
	}
	Update_Mag_Field(rp.mag_field);

	clear_am3();
}

void SimulationManager::ReInit_Physics_Modules()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Physics_Modules"<<std::endl;
	ph.oSyn.clear_internal_arrays();
	ph.oSynP.clear_internal_arrays();
	ph.oComp.clear_internal_arrays();
	ph.oHadIC.clear_internal_arrays();
	ph.oPair.clear_internal_arrays();
	ph.oBH.clear_internal_arrays();
	ph.oPhotoPion.clear_internal_arrays();
	ph.oProtonProton.clear_internal_arrays();
	ph.oPionDec.clear_internal_arrays();
	ph.oMuonDec.clear_internal_arrays();
	ph.oEscape.clear_internal_arrays();
	ph.oInj.clear_internal_arrays();
	ph.oExtraCool.clear_internal_arrays();

	for (int i = 0; i < dat.nbins_pho; i++) dat.photons_on_had_grid[i] = 0.0;
}

void SimulationManager::clear_particle_densities()
{
    if(verbose)
        std::cout<<"Sim.Manager: clear_particle_densities"<<std::endl;
	dat.resize_particle_arrays();
	dat.clear_all_particle_arrays();

	step_counter=0;
}

void SimulationManager::clear_am3()
{
    if(verbose)
        std::cout<<"Sim.Manager: clear_particle_densities"<<std::endl;

	clear_particle_densities();

	ReInit_ProtonNeutron();
	ReInit_Pion();
	ReInit_Muon();
	ReInit_Neutrino();
	ReInit_Lep();
	ReInit_Phot();
	ReInit_Physics_Modules();
	Delete_Solver_Algorithms();
	Initialize_Solver_Algorithms();
}

void SimulationManager::ReInit_ProtonNeutron()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_ProtonNeutron"<<std::endl;
		
	for (auto& vecRef : Vec_all_proton_neutron) {
		vecRef.get().resize(dat.nbins_had);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}
void SimulationManager::ReInit_Pion()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Pion"<<std::endl;
		
	for (auto& vecRef : Vec_all_pion) {
		vecRef.get().resize(dat.nbins_had);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}
void SimulationManager::ReInit_Muon()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Muon"<<std::endl;
		
	for (auto& vecRef : Vec_all_muon) {
		vecRef.get().resize(dat.nbins_had);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}
void SimulationManager::ReInit_Neutrino()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Neutrino"<<std::endl;

	for (auto& vecRef : Vec_all_neutrino) {
		vecRef.get().resize(dat.nbins_nu);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}

void SimulationManager::ReInit_Lep()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Lep"<<std::endl;

	for (auto& vecRef : Vec_all_pair) {
		vecRef.get().resize(dat.nbins_lep);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}

void SimulationManager::ReInit_Phot()
{
    if(verbose)
        std::cout<<"Sim.Manager: ReInit_Phot"<<std::endl;

	for (auto& vecRef : Vec_all_photon) {
		vecRef.get().resize(dat.nbins_pho);
		std::fill(vecRef.get().begin(), vecRef.get().end(), 0.);
	}
}

// switches
// #########################################################################



void SimulationManager::print_process_switches()
{
	// string in_types[3] = {"no inj.", "power-law", "broken power-law"};

	cout << "AM3 has the following switches (at step: " << step_counter << ")\n"
		<< "estimate maximum energies: " << estimate_max_energies << "\n"
		<< "parse sed components: " << process_parse_sed << "\n"
		<< "escape: " << process_escape << "\n"
		<< "expansion: " << process_expansion << "\n"
		<< "adiabatic: " << process_adiabatic_cooling << "\n"
		<< "synchrotron:\n  e+/-: " << process_electron_syn << "  (em.: " << process_electron_syn_emission << ", cool.: " << process_electron_syn_cooling << ")\n"
		<< "  protons:" << process_proton_syn << "  (em.: " << process_proton_syn_emission << ", cool.: " << process_proton_syn_cooling << ")\n"
		<< "  pions:" << process_pion_syn << "  (em.: " << process_pion_syn_emission << ", cool.: " << process_pion_syn_cooling << ")\n"
		<< "  muons:" << process_muon_syn << "  (em.: " << process_muon_syn_emission << ", cool.: " << process_muon_syn_cooling << ")\n"
		<< "  syn-self-abs.:" << process_ssa << "\n"
		<< "  quantum-syn.: (em. (e+/-) " << process_quantum_syn << ", cool. (all charged): " << process_quantum_syn_cooling << ")\n"
		<< "inv. Compton:\n  e+/-: " << process_electron_compton
		<< "  (em. " << ": "
		<< process_electron_compton_emission << ", cool.: " << process_electron_compton_cooling << " (continuous))\n"
		<< "  photon loss due to upscattering: " << process_compton_photon_energy_loss << "\n"
		<< "  protons:" << process_proton_compton << "  (em. (step approx.): " << process_proton_compton_emission << ", no cooling)\n"
		<< "  pions:" << process_pion_compton << "  (em. (step approx.): " << process_pion_compton_emission << ", cont. cool.: " << process_pion_compton_cooling << ")\n"
		<< "  muons:" << process_muon_compton << "  (em. (step approx.): " << process_muon_compton_emission << ", cont. cool.: " << process_muon_compton_cooling << ")\n"
		<< "pair prod. (gamma+gamma->e+e)" << process_annihilation
		<< "  (photon loss.: " << process_annihilation_cooling << ", e+/- source (feedback): " << process_annihilation_emission
		<< (optimize_annihilation_pair_emission == 1 ? "(opt. 14-bin kernel)" : "(full kernel)") << ")\n"
		<< "'hadronic' processes (below): " << process_hadronic << "\n"
		<< " Pion decay: " << process_pion_decay << " Muon decay:" << process_muon_decay << ")\n"
		<< "proton Bethe-Heitler: " << process_bethe_heitler << "  (em.: " << process_bethe_heitler_emission
		<< ", cool.: " << process_bethe_heitler_cooling << ")\n"
		<< "proton photo-pion: " << process_photopion << "  (em.: " << process_photopion_emission 
		<< ", cool.: " << process_photopion_cooling
		<< ", photon loss: " << process_photopion_photon_loss << ")\n" 
		<< "proton p-p: " << process_pp << "  (em.: " << process_pp_emission << " , cool.: " << process_pp_cooling << ")" << endl;
}

// solver algorithms
// #########################################################################

void SimulationManager::Initialize_Solver_Algorithms(){
	
    if(verbose)
        std::cout<<"Initialize_Solver_Algorithms" <<std::endl;
	// Each particle has its own solver system! Coefficients are fed to matrices, then solver individually treats matrices
	// Pass definitions from global_defs to new solver for initialization
		// decay time in particle rest frame
	double t_nodecay_s = 1.0e7;
	double t_neutron_decay_s = 8.795e2;
	double t_pipm_decay_s = 2.6033e-8;
    //double t_pi0_decay_s = 8.52e-17;
	double t_muon_decay_s = 2.1969811e-6;
	double mass_nu = 1e-100;
	double mass_g = 1e-100;
	double dt_sec = rp.dt;
	double dt_SSC = dt_sec / T_SSC_CGS;

	// SA arguments (in this order): 
	// std::string p_name, int N_BINS, int PHOTON_GRID_OFFSET, double DX, 
	// double energy unit GeV, double Length unit cm, double time unit sec, 
	// double decay time, double mass / electron mass, double time step dt, 
	// bool process_sy, bool process_ic, bool process_decay, 
	// int solver_type, bool verbose

	// proton solver
	SA_proton = new SolverAlgorithm(
		"proton", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0, 
		t_nodecay_s, massp/masse, dt_sec,
		(process_proton_syn && process_proton_syn_cooling), process_quantum_syn_cooling,
		(process_proton_compton && process_proton_compton_cooling), 
		false,
		solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);

	// neutron solver
	SA_neutron = new SolverAlgorithm(
		"neutron", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_neutron_decay_s, massn / masse, dt_sec,
		false, false, false, false, // no neutron decay implemented 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);

	// pion solvers
	SA_Pip = new SolverAlgorithm(
		"pion_plus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspip / masse, dt_sec,
		(process_pion_syn && process_pion_syn_cooling), process_quantum_syn_cooling,
		(process_pion_compton && process_pion_compton_cooling),
		(process_pion_decay),
 		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_Pim = new SolverAlgorithm(
		"pion_minus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspim / masse, dt_sec,
		(process_pion_syn && process_pion_syn_cooling), process_quantum_syn_cooling,
		(process_pion_compton && process_pion_compton_cooling),
		(process_pion_decay), 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);

	SA_Pip_pg = new SolverAlgorithm(
		"pgamma_produced_pion_plus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspip / masse, dt_sec,
		process_pion_syn && process_pion_syn_cooling, process_quantum_syn_cooling,
		process_pion_compton && process_pion_compton_cooling,
		process_pion_decay,
 		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_Pim_pg = new SolverAlgorithm(
		"pgamma_produced_pion_minus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspim / masse, dt_sec,
		process_pion_syn && process_pion_syn_cooling, process_quantum_syn_cooling,
		process_pion_compton && process_pion_compton_cooling,
		process_pion_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
		
	SA_Pip_pp = new SolverAlgorithm(
		"pp_produced_pion_plus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspip / masse, dt_sec,
		process_pion_syn && process_pion_syn_cooling, process_quantum_syn_cooling,
		process_pion_compton && process_pion_compton_cooling,
		process_pion_decay,
 		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_Pim_pp = new SolverAlgorithm(
		"pp_produced_pion_minus", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_pipm_decay_s, masspim / masse, dt_sec,
		process_pion_syn && process_pion_syn_cooling, process_quantum_syn_cooling,
		process_pion_compton && process_pion_compton_cooling,
		process_pion_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);

	// muon solvers
	SA_MpL = new SolverAlgorithm(
		"muon_plus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		(process_muon_syn && process_muon_syn_cooling), process_quantum_syn_cooling,
		(process_muon_compton && process_muon_compton_cooling),
		(process_muon_decay), 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_MpR = new SolverAlgorithm(
		"muon_plus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		(process_muon_syn && process_muon_syn_cooling), process_quantum_syn_cooling,
		(process_muon_compton && process_muon_compton_cooling),
		(process_muon_decay), 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_MmL = new SolverAlgorithm(
		"muon_minus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		(process_muon_syn && process_muon_syn_cooling), process_quantum_syn_cooling,
		(process_muon_compton && process_muon_compton_cooling),
		(process_muon_decay), 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_MmR = new SolverAlgorithm(
		"muon_minus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		(process_muon_syn && process_muon_syn_cooling), process_quantum_syn_cooling,
		(process_muon_compton && process_muon_compton_cooling),
		(process_muon_decay), 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);

	SA_MpL_pg = new SolverAlgorithm(
		"pgamma_produced_muon_plus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MpR_pg = new SolverAlgorithm(
		"pgamma_produced_muon_plus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MmL_pg = new SolverAlgorithm(
		"pgamma_produced_muon_minus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MmR_pg = new SolverAlgorithm(
		"pgamma_produced_muon_minus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);


	SA_MpL_pp = new SolverAlgorithm(
		"pp_produced_muon_plus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MpR_pp = new SolverAlgorithm(
		"pp_produced_muon_plus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MmL_pp = new SolverAlgorithm(
		"pp_produced_muon_minus_left", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_MmR_pp = new SolverAlgorithm(
		"pp_produced_muon_minus_right", dat.nbins_had, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_muon_decay_s, massmu / masse, dt_sec,
		process_muon_syn && process_muon_syn_cooling, process_quantum_syn_cooling,
		process_muon_compton && process_muon_compton_cooling,
		process_muon_decay, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);

	// neutrino solvers
	SA_nue = new SolverAlgorithm(
		"electron_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, 
		solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_nueA = new SolverAlgorithm(
		"electron_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, 
		solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_num = new SolverAlgorithm(
		"muon_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, 
		solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_numA = new SolverAlgorithm(
		"muon_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, 
		solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);

	SA_nue_pg = new SolverAlgorithm(
		"pgamma_produced_electron_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_nueA_pg = new SolverAlgorithm(
		"pgamma_produced_electron_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_num_pg = new SolverAlgorithm(
		"pgamma_produced_muon_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_numA_pg = new SolverAlgorithm(
		"pgamma_produced_muon_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);


	SA_nue_pp = new SolverAlgorithm(
		"pp_produced_electron_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_nueA_pp = new SolverAlgorithm(
		"pp_produced_electron_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_num_pp = new SolverAlgorithm(
		"pp_produced_muon_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_numA_pp = new SolverAlgorithm(
		"pp_produced_muon_anti_neutrino", dat.nbins_nu, -dat.ind_min_energy_pho_hadgrid, dat.dlnE, 1.0, 1.0, 1.0,
		t_nodecay_s, mass_nu / masse, dt_sec,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);

	// electron positron solvers
	SA_e = new SolverAlgorithm(
		"electron", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, 
		solver_threshold_esc_dom,
		solver_threshold_matrix, 
		solver_simpleqintegration, verbose);
	SA_p = new SolverAlgorithm(
		"positron", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_ep = new SolverAlgorithm(
		"electron+positron", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	// electron components
	SA_epin = new SolverAlgorithm(
		"injected_pairs", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_eppair = new SolverAlgorithm(
		"photon_annihilated_pairs", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_epbh = new SolverAlgorithm(
		"bethe_heitler_pairs", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_eppg = new SolverAlgorithm(
		"pgamma_produced_pairs", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_eppp = new SolverAlgorithm(
		"pp_produced_pairs", dat.nbins_lep, -dat.ind_min_energy_pho, dat.dlnE, masse, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		(process_electron_syn && process_electron_syn_cooling), process_quantum_syn_cooling,
		(process_electron_compton && process_electron_compton_cooling), 
		false, 
		solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);

	// photon solvers
	SA_g = new SolverAlgorithm(
		"photon", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom,
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_g1 = new SolverAlgorithm(
		"photons_without_ext_inj", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_ginsy = new SolverAlgorithm(
		"photon_injected_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_ginic = new SolverAlgorithm(
		"photon_injected_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpairsy = new SolverAlgorithm(
		"photon_pair-produced_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpairic = new SolverAlgorithm(
		"photon_pair-produced_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gbhsy = new SolverAlgorithm(
		"photon_BH-produced_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gbhic = new SolverAlgorithm(
		"photon_BH-produced_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpgsy = new SolverAlgorithm(
		"photon_p-gamma-produced_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpgic = new SolverAlgorithm(
		"photon_p-gamma-produced_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gppsy = new SolverAlgorithm(
		"photon_p-p-produced_sy", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gppic = new SolverAlgorithm(
		"photon_p-p-produced_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpsy = new SolverAlgorithm(
		"photon_proton_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpic = new SolverAlgorithm(
		"photon_proton_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpisy = new SolverAlgorithm(
		"photon_pion_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpiic = new SolverAlgorithm(
		"photon_pion_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gmusy = new SolverAlgorithm(
		"photon_muon_syn", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gmuic = new SolverAlgorithm(
		"photon_muon_IC", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpi0_pg = new SolverAlgorithm(
		"photon_pi0_pg", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_gpi0_pp = new SolverAlgorithm(
		"photon_pi0_pp", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
	SA_ginj = new SolverAlgorithm(
		"photon_injected", dat.nbins_pho, 0, dat.dlnE, mass_g, L_SSC_CGS, T_SSC_CGS,
		t_nodecay_s, 1.0, dt_SSC,
		false, false, false, false, solver_threshold_cool_dom, solver_threshold_esc_dom, 
		solver_threshold_matrix, solver_simpleqintegration, verbose);
		
	V_photonSolvers = {
		SA_g, SA_ginsy, SA_ginic, SA_gbhsy, SA_gbhic, SA_gpairsy, SA_gpairic,
		SA_gpgsy, SA_gpgic, SA_gppsy, SA_gppic, SA_gpi0_pg, SA_gpi0_pp, SA_gpsy, SA_gpic, 
		SA_gpisy, SA_gpiic, SA_gmusy, SA_gmuic, SA_ginj
	};
}

void SimulationManager::Delete_Solver_Algorithms(){

    if(verbose)
        std::cout<<"Delete_Solver_Algorithms" <<std::endl;
		
	delete SA_proton; 
    delete SA_neutron;
	delete SA_Pip;
    delete SA_Pim;
	delete SA_Pip_pg;
    delete SA_Pim_pg;
	delete SA_Pip_pp;
    delete SA_Pim_pp;
	
	delete SA_MpL; 
    delete SA_MpR;
    delete SA_MmL;
	delete SA_MmR;
	delete SA_MpL_pg; 
    delete SA_MpR_pg;
    delete SA_MmL_pg;
	delete SA_MmR_pg;
	delete SA_MpL_pp; 
    delete SA_MpR_pp;
    delete SA_MmL_pp;
	delete SA_MmR_pp;

	delete SA_nue; 
	delete SA_nueA;
	delete SA_num;
	delete SA_numA;
	delete SA_nue_pg; 
	delete SA_nueA_pg;
	delete SA_num_pg;
	delete SA_numA_pg;
	delete SA_nue_pp; 
	delete SA_nueA_pp;
	delete SA_num_pp;
	delete SA_numA_pp;

	delete SA_e;
	delete SA_p;
	delete SA_ep;
	delete SA_epin;
	delete SA_epbh;
	delete SA_eppair;
	delete SA_eppg;
	delete SA_eppp;

	delete SA_g; delete SA_g1;
	delete SA_ginsy; delete SA_ginic;
	delete SA_gpairsy; delete SA_gpairic;
	delete SA_gbhsy; delete SA_gbhic;
	delete SA_gpgsy; delete SA_gpgic;
	delete SA_gppsy; delete SA_gppic;
	delete SA_gpsy; delete SA_gpic;
	delete SA_gpisy; delete SA_gpiic;
	delete SA_gmusy; delete SA_gmuic;
	delete SA_gpi0_pg; delete SA_gpi0_pp;
	delete SA_ginj;
}

// #########################################################################
// Evolve one time step
// #########################################################################

void SimulationManager::evolve_step()
{
    if(verbose)
        std::cout<<"evolve for 1 step" << std::endl;

	if((estimate_max_energies)&&(step_counter>0)){
		estimate_maximum_lepton_energy();
		estimate_maximum_proton_energy();
		rp.powerlaw_injection_electrons_emax = rp.estimated_electron_emax;
		rp.powerlaw_injection_protons_emax = rp.estimated_proton_emax;
		ph.oInj.Calc_IN_Electron_powerlaw();
		ph.oInj.Calc_IN_Proton_powerlaw();
	}

	auto tstart = steady_clock::now();
	if (process_hadronic)
	{
		// write LepG to dat.Radiation on had. grid
		if (profile_timing) tstart = steady_clock::now();
		Pass_LepG2HadG();
		if (profile_timing) timing[0] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		Calc_Coeff_proton_NTR();
		if (profile_timing) timing[1] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Pass_Coeff_PRO();
		if (profile_timing) timing[2] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Calc_PRO();
		if (profile_timing) timing[3] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		Pass_Coeff_NTR();
		if (profile_timing) timing[4] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Calc_NTR();
		if (profile_timing) timing[5] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		Calc_Coeff_PI();
		if (profile_timing) timing[6] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Pass_Coeff_PI();
		if (profile_timing) timing[7] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Calc_PI();
		if (profile_timing) timing[8] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		Calc_Coeff_MU();
		if (profile_timing) timing[9] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Pass_Coeff_MU();
		if (profile_timing) timing[10] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Calc_MU();
		if (profile_timing) timing[11] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		Calc_Coeff_NU();
		if (profile_timing) timing[12] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Pass_Coeff_NU();
		if (profile_timing) timing[13] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
		if (profile_timing) tstart = steady_clock::now();
		Calc_NU();
		if (profile_timing) timing[14] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	}

	if (profile_timing) tstart = steady_clock::now();
	Calc_Coeff_Lep();
	if (profile_timing) timing[15] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	if (profile_timing) tstart = steady_clock::now();
	Pass_Coeff_Lep();
	if (profile_timing) timing[16] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	if (profile_timing) tstart = steady_clock::now();
	Calc_Lep();
	if (profile_timing) timing[17] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

	if (profile_timing) tstart = steady_clock::now();
	Calc_Coeff_Phot();
	if (profile_timing) timing[18] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	if (profile_timing) tstart = steady_clock::now();
	Pass_Coeff_Phot();
	if (profile_timing) timing[19] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	if (profile_timing) tstart = steady_clock::now();
	Calc_Phot();
	if (profile_timing) timing[20] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

	++step_counter; // internal counter
}

void SimulationManager::Pass_LepG2HadG()
{ // passing the SSC.LepG to Radiation[]
	if(verbose)
		cout << "Pass photons to had. grid" << endl;
	for (int i = 0; i < dat.nbins_pho; i++)
	{ // the target photon part;
		dat.photons_on_had_grid[i] = n_SSC_CGS * dat.Grid_Lep2Had(i, dat.photons, 0, dat.nbins_pho);
	}
}

void SimulationManager::Calc_Coeff_proton_NTR()
{
	if(verbose){
		cout << " Calculate proton + neutron coefficient" << endl;
	}
	
	// // No need to re-calculate the injection at every time step 
	// // (The user can do it manually if they wish to change the injection between time steps)
	// ph.oInj.Calc_IN_Proton_powerlaw();


	// Bethe-Heitler proton cooling
	if (process_bethe_heitler && process_bethe_heitler_cooling)
		ph.oBH.Calc_BH_Cool();

	// p-gamma src+loss for protons&neutrons (same term, calculated in one loop)
	if (process_photopion && process_photopion_cooling)
	{
		int n_ph_in = int(optimize_photopion_target_photon_grid) + 1;
		ph.oPhotoPion.Calc_PhotoPion_PhotonConvolution(
			n_ph_in, optimize_photopion_target_photon_max);
		ph.oPhotoPion.Calc_PhotoPion_ProtonNeutronReinj(
			n_ph_in, optimize_photopion_target_photon_max);

		// different kernel
		ph.oPhotoPion.Calc_PhotoPion_ProtonNeutronLoss();	
	}
	
	// proton cooling from pp interactions
	if (process_pp && process_pp_cooling)
		ph.oProtonProton.Calc_PP_ProtonLoss();

	// Escape
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Proton(); 
	// 	ph.oEscape.Calc_Escape_Neutron();
	// }
}

void SimulationManager::Pass_Coeff_PRO()
{
	if(verbose)
		cout << "Pass proton coefficient" << endl;
	
	// read out terms from physics modules
	for (int i = 0; i < dat.nbins_had; i++)
	{
		// syn + IC added in solver
		Apro[i] = (
			process_adiabatic_cooling * ph.oExpansion.AAdiHad() + 
			(process_bethe_heitler && process_bethe_heitler_cooling) * ph.oBH.ABHHadP[i] +
			(process_pp && process_pp_cooling) * ph.oProtonProton.APP_PRO[i]) + ph.oExtraCool.AExtraCoolPRO[i];
		apro[i] = (
			(process_photopion && process_photopion_cooling) * ph.oPhotoPion.afPG_PRO[i] + 
			process_escape * ph.oEscape.afescPRO[i] +
			process_expansion * ph.oExpansion.afExpHad());
		qpro[i] = (
			(process_photopion && process_photopion_cooling) * ph.oPhotoPion.QPG_PROGen[i] +
			ph.oInj.inj_proton[i]);
	}
}

void SimulationManager::Calc_PRO()
{
	if(verbose)
		cout << " Calculate protons" << endl;

	SA_proton->updateDeltaT(rp.dt);
	dat.protons = SA_proton->evolve(
		rp.mag_field, dat.photons_on_had_grid, apro, Apro, qpro, dat.protons);
}

void SimulationManager::Pass_Coeff_NTR()
{
	if(verbose)
		cout << "Pass neutrons" << endl;
	// read out terms from physics modules
	for (int i = 0; i < dat.nbins_had; i++)
	{
		Antr[i] = ph.oExtraCool.AExtraCoolNTR[i];
		antr[i] = (
			(process_photopion && process_photopion_cooling) * ph.oPhotoPion.afPG_NTR[i] + 
			process_escape * ph.oEscape.afescNTR[i] +
			process_expansion * ph.oExpansion.afExpHad());
		qntr[i] = ((process_photopion && process_photopion_cooling) * ph.oPhotoPion.QPG_NTRGen[i] +
				   ph.oInj.inj_neutron[i]);
	}
}

void SimulationManager::Calc_NTR()
{
	if(verbose)
		cout << " Calculate neutrons" << endl;

	SA_neutron->updateDeltaT(rp.dt);
	dat.neutrons = SA_neutron->evolve(
		rp.mag_field, dat.photons_on_had_grid, antr, Antr, qntr, dat.neutrons);

}

void SimulationManager::Calc_Coeff_PI()
{
	if(verbose)
		cout << " Calculate pion coefficient" << endl;
	// external pion injection stored in oInj

	// p-gamma
	if (process_photopion && process_photopion_emission)
	{
		int n_ph_in = int(optimize_photopion_target_photon_grid) + 1;
		if (!(process_photopion && process_photopion_cooling))
		{	// kernel still needs to be convolved with photons
			ph.oPhotoPion.Calc_PhotoPion_PhotonConvolution(
				n_ph_in, optimize_photopion_target_photon_max);
		}
		ph.oPhotoPion.Calc_PhotoPion_Rad(
				n_ph_in, optimize_photopion_target_photon_max);
	}

	// proton-proton
	if (process_pp && process_pp_emission)
		ph.oProtonProton.Calc_PP_PionSrc(process_pp_emission_pi0_into_cascade);


	// escape
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Pipm();
	// }
}

void SimulationManager::Pass_Coeff_PI()
{
	if(verbose)
		cout << "Pass pion coefficient" << endl;
	// read out terms from physics modules
	for (int i = 0; i < dat.nbins_had; i++)
	{
		// syn + IC added in solver
		Apip[i] = process_adiabatic_cooling * ph.oExpansion.AAdiHad() + ph.oExtraCool.AExtraCoolPipm[i];
		Apim[i] = process_adiabatic_cooling * ph.oExpansion.AAdiHad() + ph.oExtraCool.AExtraCoolPipm[i];

		apip[i] = (process_escape * ph.oEscape.afescPipm[i] +
				   process_expansion * ph.oExpansion.afExpHad());
		apim[i] = (process_escape * ph.oEscape.afescPipm[i] +
				   process_expansion * ph.oExpansion.afExpHad());
		   
		qpip_pg[i] = (process_photopion && process_photopion_emission) * ph.oPhotoPion.qpip(i);
		qpip_pp[i] = (process_pp && process_pp_emission) * ph.oProtonProton.qpip(i);
		qpip[i] = qpip_pg[i] + qpip_pp[i] +  ph.oInj.inj_piplus[i];

		qpim_pg[i] = (process_photopion && process_photopion_emission) * ph.oPhotoPion.qpim(i);
		qpim_pp[i] = (process_pp && process_pp_emission) * ph.oProtonProton.qpim(i);
		qpim[i] = qpim_pg[i] + qpim_pp[i] + ph.oInj.inj_piminus[i];

		qpi0_pg[i] = (process_photopion && process_photopion_emission) * ph.oPhotoPion.qpi0(i);
		qpi0_pp[i] = (process_pp && (process_pp_emission) && process_pp_emission_pi0_into_cascade) * ph.oProtonProton.qpi0(i);
		qpi0[i] = qpi0_pg[i] + qpi0_pp[i] + ph.oInj.inj_pi0[i];
	}
}

void SimulationManager::Calc_PI()
{
	if(verbose)
		cout << " Calculate pions" << endl;

	SA_Pip->updateDeltaT(rp.dt);
	dat.pion_plus = SA_Pip->evolve(
		rp.mag_field, dat.photons_on_had_grid, apip, Apip, qpip, dat.pion_plus);

	SA_Pim->updateDeltaT(rp.dt);
	dat.pion_minus = SA_Pip->evolve(
		rp.mag_field, dat.photons_on_had_grid, apim, Apim, qpim, dat.pion_minus);


	// p-gamma pion component
	if (process_parse_sed && process_photopion && process_photopion_emission)
	{
		if(verbose)
			cout << "Calc pg-pions" << endl;

		SA_Pip_pg->updateDeltaT(rp.dt);
		dat.pion_plus_pg = SA_Pip->evolve(
			rp.mag_field, dat.photons_on_had_grid, apip, Apip, qpip_pg, 
			dat.pion_plus_pg);

		SA_Pim_pg->updateDeltaT(rp.dt);
		dat.pion_minus_pg = SA_Pip->evolve(
			rp.mag_field, dat.photons_on_had_grid, apim, Apim, qpim_pg, 
			dat.pion_minus_pg);
	}
	// p-p pion component
	if (process_parse_sed && process_pp && process_pp_emission)
	{
		if(verbose)
			cout << "Calc pp-pions" << endl;
		
		SA_Pip_pp->updateDeltaT(rp.dt);
		dat.pion_plus_pp = SA_Pip->evolve(
			rp.mag_field, dat.photons_on_had_grid, apip, Apip, qpip_pp, 
			dat.pion_plus_pp);

		SA_Pim_pp->updateDeltaT(rp.dt);
		dat.pion_minus_pp = SA_Pip->evolve(
			rp.mag_field, dat.photons_on_had_grid, apim, Apim, qpim_pp, 
			dat.pion_minus_pp);
	}

}

void SimulationManager::Calc_Coeff_MU()
{
	if(verbose)
		cout << " Calculate muon coefficient" << endl;
	// external muon injection in oInj

	// pion decay
	if (process_pion_decay)
	{
		// muons from pion decay
		ph.oPionDec.Calc_PItoMU(dat.pion_plus, dat.pion_minus);
		
		// read out total muons already to reuse decay function
		for (int i = 0; i < dat.nbins_had; i++)
		{
			qmuml_tot_dec[i] = ph.oPionDec.MmLGen(i);
			qmupl_tot_dec[i] = ph.oPionDec.MpLGen(i);
			qmumr_tot_dec[i] = ph.oPionDec.MmRGen(i);
			qmupr_tot_dec[i] = ph.oPionDec.MpRGen(i);
		}
		
		if(process_parse_sed)
		{
			if(process_photopion && process_photopion_emission)
			{
				// muons from pg produced pion decay
				ph.oPionDec.Calc_PItoMU(dat.pion_plus_pg, dat.pion_minus_pg);
				for (int i = 0; i < dat.nbins_had; i++)
				{
					qmuml_pg[i] = ph.oPionDec.MmLGen(i);
					qmupl_pg[i] = ph.oPionDec.MpLGen(i);
					qmumr_pg[i] = ph.oPionDec.MmRGen(i);
					qmupr_pg[i] = ph.oPionDec.MpRGen(i);
				}
			}
			if(process_pp && process_pp_emission)
			{
				// muons from pp produced pion decay
				ph.oPionDec.Calc_PItoMU(dat.pion_plus_pp, dat.pion_minus_pp);
				for (int i = 0; i < dat.nbins_had; i++)
				{
					qmuml_pp[i] = ph.oPionDec.MmLGen(i);
					qmupl_pp[i] = ph.oPionDec.MpLGen(i);
					qmumr_pp[i] = ph.oPionDec.MmRGen(i);
					qmupr_pp[i] = ph.oPionDec.MpRGen(i);
				}
			}
		}
		
	}


	// escape
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Mu();
	// }
}

void SimulationManager::Pass_Coeff_MU()
{
	if(verbose)
		cout << "Pass muon coefficient" << endl;
	// read out terms from physics modules
	for (int i = 0; i < dat.nbins_had; i++)
	{
		// syn + IC added in solver
		Amu[i] = process_adiabatic_cooling * ph.oExpansion.AAdiHad() + ph.oExtraCool.AExtraCoolMu[i];

		amu[i] = (process_escape * ph.oEscape.afescMu[i] +
				  process_expansion * ph.oExpansion.afExpHad());

		qmuml[i] = ph.oInj.inj_muminusleft[i] + qmuml_tot_dec[i];
		qmupl[i] = ph.oInj.inj_muminusright[i] + qmupl_tot_dec[i];
		qmumr[i] = ph.oInj.inj_muplusleft[i] + qmumr_tot_dec[i];
		qmupr[i] = ph.oInj.inj_muplusright[i] + qmupr_tot_dec[i];
	}
}

void SimulationManager::Calc_MU()
{
	if(verbose)
		cout << " Calculate muons" << endl;

	SA_MmL->updateDeltaT(rp.dt);
	dat.muon_minus_left = SA_MmL->evolve(
		rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmuml, dat.muon_minus_left);
	SA_MpL->updateDeltaT(rp.dt);
	dat.muon_plus_left = SA_MpL->evolve(
		rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupl, dat.muon_plus_left);
	SA_MmR->updateDeltaT(rp.dt);
	dat.muon_minus_right = SA_MmR->evolve(
		rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmumr, dat.muon_minus_right);
	SA_MpR->updateDeltaT(rp.dt);
	dat.muon_plus_right = SA_MpR->evolve(
		rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupr, dat.muon_plus_right);



	// p-gamma muon component
	if (process_parse_sed && process_photopion && process_photopion_emission)
	{
		SA_MmL_pg->updateDeltaT(rp.dt);
		dat.muon_minus_left_pg = SA_MmL_pg->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmuml_pg, dat.muon_minus_left_pg);
		SA_MpL_pg->updateDeltaT(rp.dt);
		dat.muon_plus_left_pg = SA_MpL_pg->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupl_pg, dat.muon_plus_left_pg);
		SA_MmR_pg->updateDeltaT(rp.dt);
		dat.muon_minus_right_pg = SA_MmR_pg->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmumr_pg, dat.muon_minus_right_pg);
		SA_MpR_pg->updateDeltaT(rp.dt);
		dat.muon_plus_right_pg = SA_MpR_pg->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupr_pg, dat.muon_plus_right_pg);
	}
	// p-p muon component
	if (process_parse_sed && process_pp && process_pp_emission)
	{
		SA_MmL_pp->updateDeltaT(rp.dt);
		dat.muon_minus_left_pp = SA_MmL_pp->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmuml_pp, dat.muon_minus_left_pp);
		SA_MpL_pp->updateDeltaT(rp.dt);
		dat.muon_plus_left_pp = SA_MpL_pp->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupl_pp, dat.muon_plus_left_pp);
		SA_MmR_pp->updateDeltaT(rp.dt);
		dat.muon_minus_right_pp = SA_MmR_pp->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmumr_pp, dat.muon_minus_right_pp);
		SA_MpR_pp->updateDeltaT(rp.dt);
		dat.muon_plus_right_pp = SA_MpR_pp->evolve(
			rp.mag_field, dat.photons_on_had_grid, amu, Amu, qmupr_pp, dat.muon_plus_right_pp);
	}
}

void SimulationManager::Calc_Coeff_NU()
{
	if(verbose)
		cout << " Calculate neutrino coefficient" << endl;
	// external neutrino injection in oInj


	// total neutrinos from pion decay
	if (process_pion_decay)
	{
		ph.oPionDec.Calc_PItoNU(dat.pion_plus, dat.pion_minus);
		// read out total neutrinos already to reuse decay function
		for (int i = 0; i < dat.nbins_nu; i++)
		{
			qnum_tot_dec[i] = process_pion_decay * ph.oPionDec.NUmGen_pi(i);
			qnuma_tot_dec[i] = process_pion_decay * ph.oPionDec.NUmAGen_pi(i);
		}
	}
	// total neutrinos from muon decay
	if (process_muon_decay)
	{
		ph.oMuonDec.Calc_MUtoNU(
			dat.muon_minus_left, dat.muon_plus_left,
			dat.muon_minus_right, dat.muon_plus_right);
			// read out total neutrinos already to reuse decay function
		for (int i = 0; i < dat.nbins_nu; i++)
		{
			qnue_tot_dec[i] = process_muon_decay * ph.oMuonDec.NUeGen_mu(i);
			qnuea_tot_dec[i] = process_muon_decay * ph.oMuonDec.NUeAGen_mu(i);
			qnum_tot_dec[i] += process_muon_decay * ph.oMuonDec.NUmGen_mu(i);
			qnuma_tot_dec[i] += process_muon_decay * ph.oMuonDec.NUmAGen_mu(i);
		}

	}
	

	// propagate components
	if(process_parse_sed)
	{
		if(process_photopion && process_photopion_emission)
		{
			// neutrinos from p-gamma produced pion decay
			if (process_pion_decay)
			{
				ph.oPionDec.Calc_PItoNU(dat.pion_plus_pg, dat.pion_minus_pg);
			}
			// neutrinos from p-gamma produced muon decay
			if (process_muon_decay)
			{
				ph.oMuonDec.Calc_MUtoNU(
					dat.muon_minus_left_pg, dat.muon_plus_left_pg,
					dat.muon_minus_right_pg, dat.muon_plus_right_pg);
			}
			// read out pg prod. neutrinos already to reuse decay function
			for (int i = 0; i < dat.nbins_nu; i++)
			{
				qnue_pg[i] = process_muon_decay * ph.oMuonDec.NUeGen_mu(i);
				qnuea_pg[i] = process_muon_decay * ph.oMuonDec.NUeAGen_mu(i);
				qnum_pg[i] = (
					process_muon_decay * ph.oMuonDec.NUmGen_mu(i) +
					process_pion_decay * ph.oPionDec.NUmGen_pi(i));
				qnuma_pg[i] = (
					process_muon_decay * ph.oMuonDec.NUmAGen_mu(i) +
					process_pion_decay * ph.oPionDec.NUmAGen_pi(i));
			}
		}
		if(process_pp && process_pp_emission)
		{
			// neutrinos from p-p produced pion decay
			if (process_pion_decay)
			{
				ph.oPionDec.Calc_PItoNU(dat.pion_plus_pp, dat.pion_minus_pp);
			}
			// neutrinos from p-p produced muon decay
			if (process_muon_decay)
			{
				ph.oMuonDec.Calc_MUtoNU(
					dat.muon_minus_left_pp, dat.muon_plus_left_pp,
					dat.muon_minus_right_pp, dat.muon_plus_right_pp);
			}
			// read out pp produced neutrinos already to reuse decay function
			for (int i = 0; i < dat.nbins_nu; i++)
			{
				qnue_pp[i] = process_muon_decay * ph.oMuonDec.NUeGen_mu(i);
				qnuea_pp[i] = process_muon_decay * ph.oMuonDec.NUeAGen_mu(i);
				qnum_pp[i] = (
					process_muon_decay * ph.oMuonDec.NUmGen_mu(i) +
					process_pion_decay * ph.oPionDec.NUmGen_pi(i));
				qnuma_pp[i] = (
					process_muon_decay * ph.oMuonDec.NUmAGen_mu(i) +
					process_pion_decay * ph.oPionDec.NUmAGen_pi(i));
			}
		}
	}

	// escape
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Nu();
	// }
}

void SimulationManager::Pass_Coeff_NU()
{
	if(verbose)
		cout << "Pass neutrino coefficient" << endl;

	// read out terms from physics modules
	for (int i = 0; i < dat.nbins_nu; i++)
	{
		Anu[i] = ph.oExtraCool.AExtraCoolNU[i];
		anu[i] = (process_escape * ph.oEscape.afescNU[i] +
				  process_expansion * ph.oExpansion.afExpHad());
				  
		qnue[i] = qnue_tot_dec[i] + ph.oInj.inj_nue[i];
		qnuea[i] = qnuea_tot_dec[i] + ph.oInj.inj_nue[i];
		qnum[i] = qnum_tot_dec[i] + ph.oInj.inj_nue[i];
		qnuma[i] = qnuma_tot_dec[i] + ph.oInj.inj_nue[i];
	}
}

void SimulationManager::Calc_NU()
{
	if(verbose)
		cout << " Calculate neutrinos" << endl;

	SA_nue->updateDeltaT(rp.dt);
	dat.neutrino_el = SA_nue->evolve(
		rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnue, dat.neutrino_el);
	SA_nueA->updateDeltaT(rp.dt);
	dat.neutrino_el_anti = SA_nueA->evolve(
		rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuea, dat.neutrino_el_anti);
	SA_num->updateDeltaT(rp.dt);
	dat.neutrino_mu = SA_num->evolve(
		rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnum, dat.neutrino_mu);
	SA_numA->updateDeltaT(rp.dt);
	dat.neutrino_mu_anti = SA_numA->evolve(
		rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuma, dat.neutrino_mu_anti);



	
	// p-gamma muon component
	if (process_parse_sed && process_photopion && process_photopion_emission)
	{
		SA_nue_pg ->updateDeltaT(rp.dt);
		dat.neutrino_el_pg = SA_nue_pg ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnue_pg, dat.neutrino_el_pg);
		SA_nueA_pg ->updateDeltaT(rp.dt);
		dat.neutrino_el_anti_pg = SA_nueA_pg ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuea_pg, dat.neutrino_el_anti_pg);
		SA_num_pg ->updateDeltaT(rp.dt);
		dat.neutrino_mu_pg = SA_num_pg ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnum_pg, dat.neutrino_mu_pg);
		SA_numA_pg ->updateDeltaT(rp.dt);
		dat.neutrino_mu_anti_pg = SA_numA_pg ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuma_pg, dat.neutrino_mu_anti_pg);
	}

	// p-p muon component
	if (process_parse_sed && process_pp && process_pp_emission)
	{
		SA_nue_pp ->updateDeltaT(rp.dt);
		dat.neutrino_el_pp = SA_nue_pp ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnue_pp, dat.neutrino_el_pp);
		SA_nueA_pp ->updateDeltaT(rp.dt);
		dat.neutrino_el_anti_pp = SA_nueA_pp ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuea_pp, dat.neutrino_el_anti_pp);
		SA_num_pp ->updateDeltaT(rp.dt);
		dat.neutrino_mu_pp = SA_num_pp ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnum_pp, dat.neutrino_mu_pp);
		SA_numA_pp ->updateDeltaT(rp.dt);
		dat.neutrino_mu_anti_pp = SA_numA_pp ->evolve(
			rp.mag_field, dat.photons_on_had_grid, anu, Anu, qnuma_pp, dat.neutrino_mu_anti_pp);
	}
}

void SimulationManager::Calc_Coeff_Lep()
{
	if(verbose){
		cout << " Calculate electron coefficient" << endl;
	}
	// // No need to re-calculate the injection at every time step 
	// // (The user can do it manually if they wish to change the injection between time staps)
	// ph.oInj.Calc_IN_Electron_powerlaw();
	
	// Pair production feedback
	if (process_annihilation && process_annihilation_emission)
	{
		if (optimize_annihilation_pair_emission)
			ph.oPair.Calc_Pair_Lep_OPT();
		else
			ph.oPair.Calc_Pair_Lep(annihilation_pair_emission_max_com_energy);
	}

	// escape 
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Lep();
	// }
	if(process_hadronic)
	{
		// hadronic electron injection components
		
		// Bethe-Heitler
		if (process_bethe_heitler && process_bethe_heitler_emission)
		{
			int n_el_out = int(optimize_bethe_heitler_outgoing_pairs_grid) + 1;
			ph.oBH.Calc_BH_Rad(
				n_el_out, optimize_bethe_heitler_incoming_protons_min,
				optimize_bethe_heitler_target_photon_max);
			
		}

		
		if(process_parse_sed)
		{
			if (verbose)
				std::cout << "computing muon decay to pairs terms for components" << std::endl;
			// p-gamma component
			if(process_photopion && process_photopion_emission && process_pion_decay && process_muon_decay)
			{
				ph.oMuonDec.Calc_MUtoE(
					dat.muon_minus_left_pg, dat.muon_plus_left_pg,
					dat.muon_minus_right_pg, dat.muon_plus_right_pg);
				// read out total muons already to reuse decay function
				for (int i = 0; i < dat.nbins_lep; i++)
				{
					qepg[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2EGen_mu, 0, dat.nbins_lep);
					qppg[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2PGen_mu, 0, dat.nbins_lep);
				}
			}
			// p-p component
			if(process_pp && process_pp_emission && process_pion_decay && process_muon_decay)
			{
				ph.oMuonDec.Calc_MUtoE(
					dat.muon_minus_left_pp, dat.muon_plus_left_pp,
					dat.muon_minus_right_pp, dat.muon_plus_right_pp);
				// read out total muons already to reuse decay function
				for (int i = 0; i < dat.nbins_lep; i++)
				{
					qepp[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2EGen_mu, 0, dat.nbins_lep);
					qppp[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2PGen_mu, 0, dat.nbins_lep);
				}
			}
			
		}
		else 
		{
			if (verbose)
				std::cout << "computing muon decay to pairs terms total" << std::endl;
			// electrons from muon decays
			if (process_muon_decay)
			{
				ph.oMuonDec.Calc_MUtoE(
					dat.muon_minus_left, dat.muon_plus_left,
					dat.muon_minus_right, dat.muon_plus_right);
			}
			// read out total muons already to reuse decay function
			for (int i = 0; i < dat.nbins_lep; i++)
			{
				qe_tot_dec[i] = process_muon_decay / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2EGen_mu, 0, dat.nbins_lep);
				qp_tot_dec[i] = process_muon_decay / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oMuonDec.QMU2PGen_mu, 0, dat.nbins_lep);
			}
		}
	}
}

void SimulationManager::Pass_Coeff_Lep()
{
	if(verbose)
		cout << "Pass electron/positron coefficient" << endl;


	for (int i = 0; i < dat.nbins_lep; i++)
	{
		if (process_hadronic && process_bethe_heitler && process_bethe_heitler_emission)
		{
			qebh[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oBH.QBH_LGen, 0, dat.nbins_lep);
			qpbh[i] = 1 / Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oBH.QBH_LGen, 0, dat.nbins_lep);
		}
		else
			qebh[i] = qpbh[i] = 0.0;
		if (
			process_hadronic && process_photopion && process_photopion_emission &&
			process_pion_decay && process_muon_decay)
		{
			// read out in Calc_Coeff_Lep()
		}
		else
			qepg[i] = qppg[i] = 0.0;
		if (
			process_hadronic && process_pp && process_pp_emission &&
			process_pion_decay && process_muon_decay)
		{
			// cascade read out in Calc_Coeff_Lep()

		}
		else
			qepp[i] = qppp[i] = 0.0;
		if (process_parse_sed)
		{
			qe_tot_dec[i] = qepg[i] + qepp[i];
			qp_tot_dec[i] = qppg[i] + qppp[i];
		}

	}

	for (int i = 0; i < dat.nbins_lep; i++)
	{
		// syn + IC added in solver
		Ae[i] = process_adiabatic_cooling * ph.oExpansion.AAdiLep() + ph.oExtraCool.AExtraCoolE[i];

		ae[i] = (process_escape * ph.oEscape.afescE[i] + process_expansion * ph.oExpansion.afExpLep());

		qein[i] = ph.oInj.inj_electron[i];
		qpin[i] = ph.oInj.inj_positron[i];
		
		qepair[i] = (process_annihilation && process_annihilation_emission) * ph.oPair.epspairL(i);
		qppair[i] = (process_annihilation && process_annihilation_emission) * ph.oPair.epspairL(i);

		// total
		qele[i] = qepair[i] + qebh[i] + qe_tot_dec[i] + qein[i];
		qpos[i] = qppair[i] + qpbh[i] + qp_tot_dec[i] + qpin[i];

		if (process_merge_positrons_into_electrons)
			qep[i] = qele[i] + qpos[i];
	}


	if (process_parse_sed)
	{
		for (int i = 0; i < dat.nbins_lep; i++)
		{
			qepin[i] = qein[i] + qpin[i];
			qepbh[i] = qebh[i] + qpbh[i];
			qeppair[i] = qepair[i] + qppair[i];
			qeppg[i] = qepg[i] + qppg[i];
			qeppp[i] = qepp[i] + qppp[i];
		}
	}
}

void SimulationManager::Calc_Lep()
{
	if(verbose)
		cout << " Calculate electrons/positrons" << endl;

	if (process_merge_positrons_into_electrons)
	{
		SA_ep->updateDeltaT(rp.dt);
		dat.pairs = SA_ep->evolve(
			rp.mag_field, dat.photons, ae, Ae, qep, dat.pairs);
	}
	else
	{
		SA_e->updateDeltaT(rp.dt);
		dat.electrons = SA_e->evolve(
			rp.mag_field, dat.photons, ae, Ae, qele, dat.electrons);

		SA_p->updateDeltaT(rp.dt);
		dat.positrons = SA_p->evolve(
			rp.mag_field, dat.photons, ae, Ae, qpos, dat.positrons);

		for (int i = 0; i < dat.nbins_lep; i++){
			dat.pairs[i] = dat.electrons[i] + dat.positrons[i]; } // used for syn+ic rad.
	}

	// components (always merged)
	if (process_parse_sed)
	{

		SA_epin->updateDeltaT(rp.dt);
		dat.pairs_in = SA_epin->evolve(
			rp.mag_field, dat.photons, ae, Ae, qepin, dat.pairs_in);

		if (process_annihilation && process_annihilation_emission)
		{
			SA_eppair->updateDeltaT(rp.dt);
			dat.pairs_pair = SA_eppair->evolve(
				rp.mag_field, dat.photons, ae, Ae, qeppair, dat.pairs_pair);
		}

		if (process_bethe_heitler && process_bethe_heitler_emission)
		{
			SA_epbh->updateDeltaT(rp.dt);
			dat.pairs_bh = SA_epbh->evolve(
				rp.mag_field, dat.photons, ae, Ae, qepbh, dat.pairs_bh);
		}

		if (process_muon_decay)
		{
			SA_eppg->updateDeltaT(rp.dt);
			dat.pairs_pg = SA_eppg->evolve(
				rp.mag_field, dat.photons, ae, Ae, qeppg, dat.pairs_pg);
		}
		if (process_pp && process_pp_emission && process_muon_decay)
		{
			SA_eppp->updateDeltaT(rp.dt);
			dat.pairs_pp = SA_eppp->evolve(
				rp.mag_field, dat.photons, ae, Ae, qeppp, dat.pairs_pp);
		}
	}
}

void SimulationManager::Calc_Coeff_Phot()
{
	if(verbose)
		cout << " Calculate photon coefficient" << endl;
	// external photon injection stored in oInj

	auto tstart = steady_clock::now();
	for (int i = 0; i < dat.nbins_pho; i++)
		qgma_inj[i] = ph.oInj.inj_photon[i]; // copying external photon injection array
	if (profile_timing) timing[21] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();


	if (profile_timing) tstart = steady_clock::now();
	// synchrotron for all electron components
	if (process_electron_syn && process_electron_syn_emission)
	{
		ph.oSyn.Calc_SY_Phot_Emit(
			V_epssy, V_LepEPs, !process_parse_sed);
	}
	if (profile_timing) timing[22] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	
	
	if (profile_timing) tstart = steady_clock::now();
	// electron syn.-self-absorption
	if (process_ssa)
		ph.oSyn.Calc_SY_Phot_Sink();
	if (profile_timing) timing[23] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();


	if (profile_timing) tstart = steady_clock::now();
	// electron inverse Compton scattering
	// photon source terms
	if (process_electron_compton && process_electron_compton_emission)
	{
		int nphotout = int(optimize_compton_emission_grid) + 1;
		int nphotin = int(optimize_compton_target_grid) + 1;
		ph.oComp.Calc_IC_Phot_Rad(
			nphotout, nphotin, 
			optimize_compton_target_emax, optimize_compton_emission_emin, 
			V_epsic, V_LepEPs, !process_parse_sed);
	}
	if (profile_timing) timing[24] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	
	if (profile_timing) tstart = steady_clock::now();
	// photon loss term
	if  (process_electron_compton && process_compton_photon_energy_loss)
		ph.oComp.Calc_IC_Phot_Loss();
	if (profile_timing) timing[25] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	

	if (profile_timing) tstart = steady_clock::now();
	// pair production loss term
	if (process_annihilation && process_annihilation_cooling)
		ph.oPair.Calc_Pair_Phot();
	if (profile_timing) timing[26] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();


	if (process_hadronic)
	{

		if (profile_timing) tstart = steady_clock::now();
		// p-gamma
		if (process_photopion && process_photopion_photon_loss)
			ph.oPhotoPion.Calc_PhotoPion_PhotonLoss();
		if (profile_timing) timing[27] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// proton Synchrotron
		if (process_proton_syn && process_proton_syn_emission)
			ph.oSynP.Calc_SY_PRO();
		if (profile_timing) timing[28] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// proton inverse Compton
		if (process_proton_compton && process_proton_compton_emission)
			ph.oHadIC.Calc_PIC();
		if (profile_timing) timing[29] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// pion syn rad
		if (process_pion_syn && process_pion_syn_emission)
			ph.oSynP.Calc_SY_Pi();
		if (profile_timing) timing[30] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// pion IC rad
		if (process_pion_compton && process_pion_compton_emission)
			ph.oHadIC.Calc_PiIC();
		if (profile_timing) timing[31] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// muon syn rad
		if (process_muon_syn && process_muon_syn_emission)
			ph.oSynP.Calc_SY_Mu();
		if (profile_timing) timing[32] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		// muon IC rad
		if (process_muon_compton && process_muon_compton_emission)
			ph.oHadIC.Calc_MuIC();
		if (profile_timing) timing[33] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();

		if (profile_timing) tstart = steady_clock::now();
		for (int i = 0; i < dat.nbins_pho; i++)
			qgma_pi0[i] = qgma_pi0_pg[i] = qgma_pi0_pp[i] = 0;
		if (process_pion_decay)
		{
			if(process_pp && process_pp_emission && !process_pp_emission_pi0_into_cascade)
			{
				// use different implementation as direct source term 
				// following Kafexhiu et al. 2014
				ph.oProtonProton.Calc_PP_P2Pi02GG();
				for (int i = 0; i < dat.nbins_pho; i++)
				{
					qgma_pi0_pp[i] = 1.0 / Rate_SSC_CGS * dat.Grid_Had2Lep(
						i, ph.oProtonProton.epsilon_gamma_p2pi02GG, 0, dat.nbins_pho);
					
				}
			}
			else
			{
				for (int i = 0; i < dat.nbins_pho; i++) qgma_pi0_pp[i] = 0.0;
			}

			if (process_parse_sed)
			{
				if(process_photopion && process_photopion_emission)
				{
					// photos from p-gamma produced pi0 decay
					ph.oPionDec.Calc_PItoG(qpi0_pg);
					// read out total pions already to reuse decay function
					for (int i = 0; i < dat.nbins_pho; i++)
						qgma_pi0_pg[i] = 1.0 / Rate_SSC_CGS * dat.Grid_Had2Lep(
							i, ph.oPionDec.QPI2GGen, 0, dat.nbins_pho);
				}
				if(process_pp && process_pp_emission)
				{
					// // photons from p-p produced pi0 decay
					if(process_pp_emission_pi0_into_cascade)
					{
						// read out photons via pi0 decay treatment as for p-gamma
						ph.oPionDec.Calc_PItoG(qpi0_pp);
						// read out total pions already to reuse decay function
						for (int i = 0; i < dat.nbins_pho; i++)
							qgma_pi0_pp[i] += 1.0 / Rate_SSC_CGS * dat.Grid_Had2Lep(
								i, ph.oPionDec.QPI2GGen, 0, dat.nbins_pho);
					}
				}
				for (int i = 0; i < dat.nbins_pho; i++)
					qgma_pi0[i] = qgma_pi0_pg[i] + qgma_pi0_pp[i];
			}
			else
			{
				// total photos from p-gamma produced pi0 decay
				ph.oPionDec.Calc_PItoG(qpi0);
				// read out total pions already to reuse decay function
				for (int i = 0; i < dat.nbins_pho; i++)
					qgma_pi0[i] = 1.0 / Rate_SSC_CGS * dat.Grid_Had2Lep(
						i, ph.oPionDec.QPI2GGen, 0, dat.nbins_pho);
			}
		}
		if (profile_timing) timing[34] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
			
	}

	if (profile_timing) tstart = steady_clock::now();
	// escape (after hadronic component calculation - not relevant?)
	// not needed - only updated when user changes timescale or fraction
	// if (process_escape)
	// {
	// 	ph.oEscape.Calc_Escape_Phot();
	// }
	if (profile_timing)
	{
		timing[35] = duration_cast<nanoseconds>(steady_clock::now()-tstart).count();
	}
	
}

void SimulationManager::Pass_Coeff_Phot()
{
	if(verbose)
		cout << "Pass photon coefficient" << endl;

	if(process_hadronic) 
	{
		for (int i = 0; i < dat.nbins_pho; i++)
		{ // photon source and sink from hadronic interactions

			// qgma_pi0[i] = process_pion_decay * dat.Grid_photon_Had2Lep_q(i, ph.oPionDec.QPI2GGen);
			// protons
			qgma_psy[i] = (process_proton_syn && process_proton_syn_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oSynP.epsilonsyP, 0, dat.nbins_pho);
			qgma_pic[i] = (process_proton_compton && process_proton_compton_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oHadIC.epsilonPIC, 0, dat.nbins_pho);
			// pions
			qgma_pisy[i] = (process_pion_syn && process_pion_syn_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oSynP.epsilonsyPi, 0, dat.nbins_pho);
			qgma_piic[i] = (process_pion_compton && process_pion_compton_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oHadIC.epsilonPiIC, 0, dat.nbins_pho);
			// muons
			qgma_musy[i] = (process_muon_syn && process_muon_syn_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oSynP.epsilonsyMu, 0, dat.nbins_pho);
			qgma_muic[i] = (process_muon_compton && process_muon_compton_emission) \
				/ Rate_SSC_CGS * dat.Grid_Had2Lep(i, ph.oHadIC.epsilonMuIC, 0, dat.nbins_pho);

			qgma_had[i] = (
				qgma_pi0[i] + qgma_psy[i] + qgma_pic[i] + 
				qgma_pisy[i] + qgma_piic[i] + qgma_musy[i] + qgma_muic[i]);

			agma_pg[i] = (process_photopion && process_photopion_photon_loss) \
				* T_SSC_CGS * dat.Grid_Had2Lep(i, ph.oPhotoPion.afPG_Rad, 0, dat.nbins_pho_hadgrid);
		}
	}
	else
	{
		for (int i = 0; i < dat.nbins_pho; i++)
			qgma_had[i] = agma_pg[i] = 0.0;
	}

	for(int i=0; i < dat.nbins_pho; i++) 
	{
		Agma[i] = ph.oExtraCool.AExtraCoolG[i];
		agma[i] = (
			(process_annihilation && process_annihilation_cooling) * ph.oPair.afpairG[i] 
			+ (process_electron_syn && process_ssa) * ph.oSyn.afsyG[i] 
			+ (process_electron_compton && process_compton_photon_energy_loss) * ph.oComp.aficG[i]
			+ process_expansion * ph.oExpansion.afExpLep()
			+ process_escape * ph.oEscape.afescG[i] + agma_pg[i]);

		// total = all syn + all ic + all had + all extern
		qgma[i] = qgma_sy[i] + qgma_ic[i] + qgma_had[i] + qgma_inj[i];
		// qgma w/o external photons
		qgma1[i] = qgma_sy[i] + qgma_ic[i] + qgma_had[i];
	}
}

void SimulationManager::Calc_Phot()
{
	if(verbose)
		cout << " Calculate photons" << endl;
	// evolve only first component, if not parse_sed
	int N_calc = Vec_all_photon_arrays.size();
	if (!process_parse_sed)
		N_calc = 1;

	// A and a the same for all photon species
	for (int j = 0; j < N_calc; j++) // for all components
	{
		V_photonSolvers[j]->updateDeltaT(rp.dt);
		Vec_all_photon_arrays[j].get() = V_photonSolvers[j]->evolve(
			rp.mag_field, dat.photons, agma, Agma, 
			Vec_all_photon_source_arrays[j].get(), Vec_all_photon_arrays[j].get());

	}
	// evolve photons without injection
	SA_g1->updateDeltaT(rp.dt);
	dat.photons_except_injected = SA_g1->evolve(
		rp.mag_field, dat.photons, agma, Agma, qgma1, dat.photons_except_injected);

}



// update Bfield
// #########################################################################

void SimulationManager::Update_Mag_Field(double b_Gauss)
{
	
	if(verbose){cout << "Magnetic field strength updated to "<< b_Gauss << endl;}
	rp.mag_field     = b_Gauss;
	ph.oSyn.b_gauss  = b_Gauss;
	ph.oSynP.b_gauss = b_Gauss;
	
	// electron SY
	ph.oSyn.reinitialize_empty_kernels();
	if((process_electron_syn && process_electron_syn_emission) or (process_electron_syn && process_ssa))
		ph.oSyn.initialize_kernels(process_quantum_syn);
	
	if(verbose)
		cout << "for e+/-" << endl;

	// Had Syn
	if(process_hadronic)
	{
		ph.oSynP.reinitialize_empty_kernels();
		ph.oSynP.initialize_kernels(
			(process_proton_syn && process_proton_syn_emission), (process_pion_syn && process_pion_syn_emission),
			(process_muon_syn && process_muon_syn_emission));
		
		if(verbose)
		{
			cout << " and for hadrons (proton: " << (process_proton_syn && process_proton_syn_emission) 
			     << " / pion: " << (process_pion_syn && process_pion_syn_emission) 
				 << " / muon: " << (process_muon_syn && process_muon_syn_emission) 
				 <<")" << endl;
		}
	}
}




// max. energies
// #########################################################################

// Estimate the maximum Lepton energy by balancing loss rates and Acceleration 

// Here, B(x) terms (which are only small corrections) are neglected
void SimulationManager::estimate_maximum_lepton_energy()
{	
    if(verbose)
        std::cout<<"estimating maximum lepton energy" <<std::endl;
	vector<double> total_loss(dat.nbins_lep, 0.0);
	for (int i = 0; i< dat.nbins_lep; i ++){
		total_loss[i] = -(process_electron_syn && process_electron_syn_cooling)*SA_e->Asy[i] 
						-(process_electron_compton && process_electron_compton_cooling)*SA_e->Aic[i]
						-process_adiabatic_cooling*ph.oExpansion.AAdiLep();
	}

	int imax = 0; 
	// Find maximum energy by comparing losses and acceleration
	while (ph.oAcc.AAClepBohm(imax) >= total_loss[imax] && imax < dat.nbins_lep)
	{
		imax++;
	}
	rp.estimated_electron_emax = dat.egrid_lep[imax] * masse * 1e9;
}

// Same as for leptons. Using p gamma, bethe-heitler, synchrotron and adiabatic cooling
void SimulationManager::estimate_maximum_proton_energy()
{	
    if(verbose)
        std::cout<<"estimating maximum proton energy" <<std::endl;
	vector<double> total_loss(dat.nbins_had, 0.0);
	for (int i = 0; i< dat.nbins_had; i ++){
		/* double losses[] = {
			-(process_proton_syn && process_proton_syn_cooling) * SA_proton->Asy[i],
			-(process_proton_compton && process_proton_compton_cooling) * SA_proton->Aic[i],
			-process_adiabatic_cooling * ph.oExpansion.AAdiHad(),
			(process_photopion && process_photopion_cooling) * ph.oPhotoPion.afPG_PRO[i],
			-(process_bethe_heitler && process_bethe_heitler_cooling) * ph.oBH.ABHHadP[i]};
		max_Loss[i] = *std::max_element(losses, losses+4); // Find maximum rate */
		total_loss[i] = -(process_proton_syn && process_proton_syn_cooling) * SA_proton->Asy[i]
						-(process_proton_compton && process_proton_compton_cooling) * SA_proton->Aic[i]
						-process_adiabatic_cooling * ph.oExpansion.AAdiHad()
						+(process_photopion && process_photopion_cooling) * ph.oPhotoPion.afPG_PRO[i]
						-(process_pp && process_pp_cooling) * ph.oProtonProton.APP_PRO[i]
						-(process_bethe_heitler && process_bethe_heitler_cooling) * ph.oBH.ABHHadP[i];
	}

	int imax = 0; 
	// Find maximum energy by comparing losses and acceleration
	while (ph.oAcc.AAChadBohm(imax) >= total_loss[imax] && imax < dat.nbins_had)
	{
		imax++;
	}

	rp.estimated_proton_emax = dat.egrid_had[imax] * 1e9;
}

void SimulationManager::estimate_memory_usage()
{
	cout << "Approximate memory usage with current configuration:\n\n"
		<< "N bins: photons: " << dat.nbins_pho << ", " 
		<< "pairs: " << dat.nbins_lep << ", " 
		<< "neutrinos: " << dat.nbins_nu << ", " 
		<< "hadronic grid: " << dat.nbins_had << "\n\n";
		
	int IC_em_size = dat.nbins_lep * std::min(dat.nbins_pho, optimize_compton_target_emax)/(1+int(optimize_compton_target_grid)) \
		* (dat.nbins_pho-optimize_compton_emission_emin)/(1+int(optimize_compton_emission_grid)) * 4 /1024/1024;

	cout << "biggest kernel sizes:\n"  
		<< "pair IC em.: " << dat.nbins_lep << " x " 
		<< std::min(dat.nbins_pho, optimize_compton_target_emax) << (optimize_compton_target_grid-1 ? "" : "/2")  << " x " 
		<< (dat.nbins_pho-optimize_compton_emission_emin) << (optimize_compton_emission_grid-1 ? "" : "/2") << " x 4 / 1024² = "
		<< IC_em_size << " MB\n";
		
	int pairprod_em_size =  (dat.nbins_lep + 1) * dat.nbins_pho * dat.nbins_pho * 8 /1024/1024;
	if (!optimize_annihilation_pair_emission) {
		cout << "pair prod. em.: " << dat.nbins_lep +1 << " x " << dat.nbins_pho << " x " << dat.nbins_pho << " x 8 / 1024² = "
		<< pairprod_em_size << " MB\n";
	}
	else {
		cout << "pair prod. em.: 0 MB (opt. 14-bin kernel) \n";
	}
	

	int BH_em_size = (dat.nbins_had-optimize_bethe_heitler_incoming_protons_min) *std::min(dat.nbins_pho, optimize_bethe_heitler_target_photon_max) \
		* dat.nbins_lep/(1+int(optimize_bethe_heitler_outgoing_pairs_grid))* 4 /1024/1024;
	cout << "BH rad.: " << dat.nbins_had - optimize_bethe_heitler_incoming_protons_min << " x " 
		<< std::min(dat.nbins_pho, optimize_compton_target_emax) << " x " 
		<< dat.nbins_lep << (optimize_bethe_heitler_outgoing_pairs_grid-1 ? "" : "/2") << " x 4 / 1024² = "
		<< BH_em_size << " MB\n";
		
}