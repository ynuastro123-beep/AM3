#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <pybind11/buffer_info.h>
#include <pybind11/functional.h>

namespace py = pybind11;

#include "AM3/global_defs.h"
#include "AM3/consts.h"
#include "AM3/math.h"
#include "AM3/SimulationManager.h"
#include "AM3/PhysicsHandler.h"
#include "AM3/RunParams.h"
#include "AM3/AM3Arrays.h"
#include "AM3/Acceleration.h"
#include "AM3/BetheHeitler.h"
#include "AM3/Escape.h"
#include "AM3/ExtraCooling.h"
#include "AM3/Expansion.h"
#include "AM3/HadronicSynchrotron.h"
#include "AM3/HadronicInverseCompton.h"
#include "AM3/Injection.h"
#include "AM3/InverseCompton.h"
#include "AM3/MuonDecay.h"
#include "AM3/PairProduction.h"
#include "AM3/PionDecay.h"
#include "AM3/PhotoPion.h"
#include "AM3/ProtonProton.h"
#include "AM3/Synchrotron.h"
#include "AM3/AM3.h"

#include <cmath>
#include <iostream>
#include <functional>

#define GET_ARGS(classtype, function, type, shape)     \
	[](classtype &a) {                                 \
		return py::array_t<type>(                      \
			py::buffer_info(                           \
				a.function(),                          \
				sizeof(type),                          \
				py::format_descriptor<type>::format(), \
				1,                                     \
				{(size_t)shape},                       \
				{sizeof(type)}));                      \
	},                                                 \
		py::return_value_policy::copy

#define GET_ARGS_VEC(classtype, function, type)        \
	[](classtype &a) {                                 \
		return py::array_t<type>(                      \
			a.function().size(),                       \
			a.function().data());                      \
	},                                                 \
		py::return_value_policy::copy

// [](AM3 &a ){
// int array_size = sizeof();

// 	return py::array_t<double>(
// 		py::buffer_info(
// 			a.get_egrid_lep(),
// 			sizeof(double),
// 			py::format_descriptor<double>::format(),
// 			1,
// 			{(size_t) NBINS_LEP},
// 			{sizeof(double)}
// 		)
// 	);
// },
// py::return_value_policy::copy



#define SET_ARGS(classtype, function, type) \
	[](classtype &a, py::array_t<type> array) { \
		py::buffer_info buf = array.request(); \
	    if (buf.ndim != 1) { \
	        throw std::runtime_error("Number of dimensions must be one and/ or array size is wrong"); \
		} \
		double *ptr = (double *) buf.ptr; \
	    a.function(ptr); }

		
#define SET_ARGS_VEC(classtype, function, type) \
	[](classtype &a, py::array_t<type> array) { \
		py::buffer_info buf = array.request(); \
	    if (buf.ndim != 1) { \
	        throw std::runtime_error("Number of dimensions must be one and/ or array size is wrong"); \
		} \
		a.function(std::vector<type>(array.data(), array.data() + array.size()));}



PYBIND11_MODULE(am3, am3lib)
{
    am3lib.doc() = "AM3 python bindings";
    am3lib.attr("__version__") = AM3_VERSION;
	py::class_<AM3> am3(am3lib, "AM3");
	// am3.def(py::init<SimulationManager &, RunParams &, AM3Arrays &>());
	am3.def(py::init<>());
	
	
	// #########################################################################
	// General functions
	am3.def("init_kernels", &AM3::init_kernels, py::arg("verbose") = true, "Initialize kernels.\nThis action may take a while, depending on which interaction channels are turned on and on the sizes of the energy grids.");
	am3.def("clear_particle_densities", &AM3::clear_particle_densities, 
		"Set all current particle densities to zero.");
	am3.def("clear_am3", &AM3::clear_am3, 
		"Set all current particle densities and injection rates to zero.");
	am3.def("evolve_step", &AM3::evolve_step, "evolve one step");
	
	am3.def("get_verbosity_level", &AM3::get_verbosity_level, 
		"Get current verbosity level.\n\nSet to 0 (minimal output) / 1 (more detailed output on simulation steps).\nDefault:0\n\n");
	am3.def("set_verbosity_level", &AM3::set_verbosity_level, "Set verbosity level.\n\nSet to 0 (minimal output) / 1 (more detailed output on simulation steps).\nDefault:0\n\n");
	
	am3.def("init_shared_kernels", &AM3::init_shared_kernels, py::arg("existing_am3"), py::arg("verbose") = false, "Share the kernels of another AM³ instance. Requires the same process switches/optimizations and energy grid.");
	am3.def("estimate_memory_usage", &AM3::estimate_memory_usage, "Prints a simple estimate of the memory usage of the biggest kernels.");

	
	// #########################################################################
	// functions to turn on and off different processes
	am3.def("print_process_switches", &AM3::print_process_switches, "Print out the current switch values for all processes");

	am3.def("set_lep_optimizer_on", &AM3::set_lep_optimizer_on, "Include or exclude leptonic optimization routines.\nSetting to 1 turns on the necessary selection of switches for optimization of leptonic processes.\nSet to 0 (off) / 1 (on)");
	am3.def("set_had_optimizer_on", &AM3::set_had_optimizer_on, "Include or exclude hadronic optimization routines. Setting to 1 turns on the necessary selection of switches for optimization of hadronic processes.\nSet to 0 (off) / 1 (on)");

	//  Getters

	am3.def("get_estimate_max_energies", &AM3::get_estimate_max_energies, "Self-consistently calculate the maximum energies of electrons and protons based on interaction vs. acceleration timescales.\nThis action resets injection of electrons and protons and therefore overrides previously defined injection.\nSet to 0 (off) / 1 (on)");

	am3.def("get_process_parse_sed", &AM3::get_process_parse_sed, "Check whether photons from different processes are currently being tracked in separate arrays.\nSee `set_process_parse_sed`.");
	am3.def("get_process_hadronic", &AM3::get_process_hadronic, "Check the current value of the master switch that controls the inclusion of all hadronic processes.\nSee `set_process_hadronic`.\nNote also the values of each switch for the individual hadronic processes."); 
	am3.def("get_process_merge_positrons_into_electrons", &AM3::get_process_merge_positrons_into_electrons, "Check whether positron and electron densities are currently being added up in the same array.\nIf on, the added densities of eletrons and positrons can be checked with get_pairs().\nSee `set_process_merge_positrons_into_electrons`.");
	// escape
	am3.def("get_process_escape", &AM3::get_process_escape, "Check whether physical escape from the region is currently included or excluded.\nSee `set_process_escape`.");
	// expansion related
	am3.def("get_process_expansion", &AM3::get_process_expansion, "Check whether time-dependent dilution of the particle densities due to volume expansion is currently included or excluded.\nSee `set_process_expansion`.");
	am3.def("get_process_adiabatic_cooling", &AM3::get_process_adiabatic_cooling, "Check whether adiabatic cooling of charged particles due to expansion is currently included or excluded.\nSee `set_process_adiabatic_cooling`.");
	
	// Synchrotron
	am3.def("get_process_electron_syn", &AM3::get_process_electron_syn, "Check the current value of the master switch for electron/positron synchrotron emission and cooling.\nSee `set_process_electron_syn`.\nNote also the value of the individual switches `get_process_electron_syn_emission()` and `get_process_electron_syn_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_electron_syn_emission", &AM3::get_process_electron_syn_emission, "Check whether electron/positron synchrotron emission is currently on or off.\nSee `set_process_electron_syn_emission`.");
	am3.def("get_process_electron_syn_cooling", &AM3::get_process_electron_syn_cooling, "Check whether electron/positron synchrotron cooling is currently on or off.\nSee `set_process_electron_syn_cooling`.");
	am3.def("get_process_quantum_syn", &AM3::get_process_quantum_syn, "Check whether the quantum regime is currently included or excluded for the synchrotron emission from electrons and positrons.\nSee `set_process_quantum_syn`.");
	am3.def("get_process_quantum_syn_cooling", &AM3::get_process_quantum_syn_cooling, "Check whether the quantum synchrotron regime is currently included or excluded for the cooling of all charged particles.\nSee `set_process_quantum_syn_cooling`.");
	am3.def("get_process_ssa", &AM3::get_process_ssa, "Check whether synchrotron self-absorption by electrons and positrons is currently included or excluded.\nSee `set_process_ssa`.");
	am3.def("get_process_proton_syn", &AM3::get_process_proton_syn, "Check the current value of the master switch for proton synchrotron emission and cooling.\nSee `set_process_proton_syn`.\nNote also the value of the individual switches 'get_process_proton_syn_emission()' and 'get_process_proton_syn_cooling()', which control emission and cooling individually.");
	am3.def("get_process_proton_syn_emission", &AM3::get_process_proton_syn_emission, "Check the current value of the switch that controls proton synchrotron emission.\nSee `set_process_proton_syn_emission`.\nNote also the value of the master switch `get_process_proton_syn()`, which controls both emission and cooling.");
	am3.def("get_process_proton_syn_cooling", &AM3::get_process_proton_syn_cooling, "Check the current value of the switch that controls proton synchrotron cooling.\nSee `set_process_proton_syn_cooling`.\nNote also the value of the master switch `get_process_proton_syn()`, which controls both emission and cooling.");
	am3.def("get_process_pion_syn", &AM3::get_process_pion_syn, "Check the current value of the master switch for pion synchrotron emission and cooling.\nSee `set_process_pion_syn`.\nNote also the value of the individual switches `get_process_pion_syn_emission()` and `get_process_pion_syn_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_pion_syn_emission", &AM3::get_process_pion_syn_emission, "Check the current value of the switch that controls pion synchrotron emission.\nSee `set_process_pion_syn_emission`.\nNote also the value of the master switch `get_process_pion_syn()`, which controls both emission and cooling.");
	am3.def("get_process_pion_syn_cooling", &AM3::get_process_pion_syn_cooling, "Check the current value of the switch that controls pion synchrotron cooling.\nSee `set_process_pion_syn_cooling`.\nNote also the value of the master switch `get_process_pion_syn()`, which controls both emission and cooling.");
	am3.def("get_process_muon_syn", &AM3::get_process_muon_syn, "Check the current value of the master switch for muon synchrotron emission and cooling.\nSee `set_process_muon_syn`.\nNote also the value of the individual switches `get_process_muon_emission()` and `get_process_muon_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_muon_syn_emission", &AM3::get_process_muon_syn_emission, "Check the current value of the switch that controls muon synchrotron emission.\nSee `set_process_muon_syn_emission`.\nNote also the value of the master switch `get_process_muon_syn()`, which controls both emission and cooling.");
	am3.def("get_process_muon_syn_cooling", &AM3::get_process_muon_syn_cooling, "Check the current value of the switch that controls muon synchrotron cooling.\nSee `set_process_muon_syn_cooling`.\nNote also the value of the master switch `get_process_muon_syn()`, which controls both emission and cooling.");

	
	// Inverse Compton
	am3.def("get_process_electron_compton", &AM3::get_process_electron_compton, "Check the current value of the master switch for electron/positron inverse Compton emission and cooling.\nSee `set_process_electron_compton`.\nNote also the value of the individual switches `get_process_electron_compton_emission()` and `get_process_electron_compton_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_electron_compton_emission", &AM3::get_process_electron_compton_emission, "Check whether electron/positron inverse Compton emission is currently on or off.\nSee `set_process_electron_compton_emission`.");
	am3.def("get_process_electron_compton_cooling", &AM3::get_process_electron_compton_cooling, "Check whether electron/positron inverse Compton cooling is currently on or off.\nSee `set_process_electron_compton_cooling`.");
	am3.def("get_process_proton_compton", &AM3::get_process_proton_compton, "Check the current value of the master switch for proton inverse Compton emission and cooling.\nSee `set_process_proton_compton`.\nNote also the value of the individual switches 'get_process_proton_compton_emission()' and 'get_process_proton_compton_cooling()', which control emission and cooling individually.");
	am3.def("get_process_proton_compton_emission", &AM3::get_process_proton_compton_emission, "Check the current value of the switch that controls proton inverse Compton emission.\nSee `set_process_proton_compton_emission`.\nNote also the value of the master switch `get_process_proton_compton()`, which controls both emission and cooling.");
	am3.def("get_process_proton_compton_cooling", &AM3::get_process_proton_compton_cooling, "Check the current value of the switch that controls proton inverse Compton cooling.\nSee `set_process_proton_compton_cooling`.\nNote also the value of the master switch `get_process_proton_compton()`, which controls both emission and cooling.");
	am3.def("get_process_pion_compton", &AM3::get_process_pion_compton, "Check the current value of the master switch for pion inverse Compton emission and cooling.\nSee `set_process_pion_compton`.\nNote also the value of the individual switches `get_process_pion_compton_emission()` and `get_process_pion_compton_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_pion_compton_emission", &AM3::get_process_pion_compton_emission, "Check the current value of the switch that controls pion inverse Compton emission.\nSee `set_process_pion_compton_emission`.\nNote also the value of the master switch `get_process_pion_compton()`, which controls both emission and cooling.");
	am3.def("get_process_pion_compton_cooling", &AM3::get_process_pion_compton_cooling, "Check the current value of the switch that controls pion inverse Compton cooling.\nSee `set_process_pion_compton_cooling`.\nNote also the value of the master switch `get_process_pion_compton()`, which controls both emission and cooling.");
	am3.def("get_process_muon_compton", &AM3::get_process_muon_compton, "Check the current value of the master switch for muon inverse Compton emission and cooling.\nSee `set_process_muon_compton`.\nNote also the value of the individual switches `get_process_muon_emission()` and `get_process_muon_cooling()`, which control emission and cooling individually.");
	am3.def("get_process_muon_compton_emission", &AM3::get_process_muon_compton_emission, "Check the current value of the switch that controls muon inverse Compton emission.\nSee `set_process_muon_compton_emission`.\nNote also the value of the master switch `get_process_muon_compton()`, which controls both emission and cooling.");
	am3.def("get_process_muon_compton_cooling", &AM3::get_process_muon_compton_cooling, "Check the current value of the switch that controls muon inverse Compton cooling.\nSee `set_process_muon_compton_cooling`.\nNote also the value of the master switch `get_process_muon_compton()`, which controls both emission and cooling.");
	// Direct Compton scattering (energy transfer from photons to pairs). Typically subdominant
	// when the energy of the cosmic-ray electrons is much larger than the target photons
	am3.def("get_process_compton_photon_energy_loss", &AM3::get_process_compton_photon_energy_loss, "Check the current value of the switch that controls photon energy losses from direct Compton.\nSee `set_process_compton_photon_energy_loss`.");


	// Secondary decays
	am3.def("get_process_pion_decay", &AM3::get_process_pion_decay, "Check the current value of the switch that controls pion decay.\nSee `set_process_pion_decay`.");
	am3.def("get_process_muon_decay", &AM3::get_process_muon_decay, "Check the current value of the switch that controls muon decay.\nSee `set_process_muon_decay`.");

	// Photon-photon pair production
	am3.def("get_process_annihilation", &AM3::get_process_annihilation, "Check the current value of the master switch for photon-photon annihilation and resulting pair production.\nSee `set_process_annihilation`.\nNote also the value of the individual switches 'get_process_annihilation_pair_emission()' and 'get_process_annihilation_cooling()', which control pair emission and photon annihilation individually.");
	am3.def("get_process_annihilation_pair_emission", &AM3::get_process_annihilation_pair_emission, "Check the current value of the switch that controls pair emission due to photon-photon interactions.\nSee `set_process_annihilation_pair_emission`.\nNote also the value of the master switch `get_process_annihilation()`, which controls both emission and cooling.");
	am3.def("get_process_annihilation_cooling", &AM3::get_process_annihilation_cooling, "Check the current value of the switch that controls the photon disappearance term due to photon-photon interactions.\nSee `set_process_annihilation_cooling`.\nNote also the value of the master switch `get_process_annihilation()`, which controls both emission and cooling.");

	// Bethe-Heitler
	am3.def("get_process_bethe_heitler", &AM3::get_process_bethe_heitler, "Check the current value of the master switch for pair production and proton cooling resulting from Bethe-Heitler interactions.\nSee `set_process_bethe_heitler`.\nNote also the value of the individual switches 'get_process_bethe_heitler_emission()' and 'get_process_bethe_heitler_cooling()', which control pair emission and photon annihilation individually.");
	am3.def("get_process_bethe_heitler_emission", &AM3::get_process_bethe_heitler_emission, "Check the current value of the switch that controls the pair emission resulting from Bethe-Heitler interactions.\nSee `set_process_bethe_heitler_emission`.\nNote also the value of the master switch `get_process_bethe_heitler()`, which controls both pair emission and proton cooling.");
	am3.def("get_process_bethe_heitler_cooling", &AM3::get_process_bethe_heitler_cooling, "Check the current value of the switch that controls proton cooling resulting from Bethe-Heitler interactions.\nSee `set_process_bethe_heitler_cooling`.\nNote also the value of the master switch `get_process_bethe_heitler()`, which controls both pair emission and proton cooling.");

	// Photopion
	am3.def("get_process_photopion", &AM3::get_process_photopion, "Check the current value of the master switch for photo-pion production and resulting proton cooling.\nSee `set_process_photopion`.\nNote also the value of the individual switches 'get_process_photopion_emission()' and 'get_process_photopion_cooling()', which control pion emission and proton cooling individually.");
	am3.def("get_process_photopion_emission", &AM3::get_process_photopion_emission, "Check the current value of the switch that controls pion emission due to photo-pion interactions.\nSee `set_process_photopion_emission`.\nNote also the value of the master switch `get_process_photopion()`, which controls both pion emission and proton cooling.");
	am3.def("get_process_photopion_cooling", &AM3::get_process_photopion_cooling, "Check the current value of the switch that controls the photon disappearance term due to photon-photon interactions.\nSee `set_process_photopion_cooling`.\nNote also the value of the master switch `get_process_photopion()`, which controls both pion emission and proton cooling.");
	am3.def("get_process_photopion_photon_loss", &AM3::get_process_photopion_photon_loss, "Check whether the photon loss term due to photopion interactions is currently included or excluded.\nSee `set_process_photopion_photon_loss`.");

	// Proton-proton
	am3.def("get_process_pp", &AM3::get_process_pp, "Check the current value of the master switch for proton-proton interactions and resulting pion production.\nSee `set_process_pp`.\nNote also the value of the individual switches 'get_process_pp_emission()' and 'get_process_pp_cooling()', which control pion  emission and proton cooling individually.");
	am3.def("get_process_pp_emission", &AM3::get_process_pp_emission, "Check the current value of the switch that controls pion emission resulting from proton-proton interactions.\nSee `set_process_pp_emission`.\nNote also the value of the master switch `get_process_pp()`, which controls both pion emission and proton cooling.");
	am3.def("get_process_pp_cooling", &AM3::get_process_pp_cooling, "Check the current value of the switch that controls proton cooling due to proton-proton interactions.\nSee `set_process_pp_cooling`.\nNote also the value of the master switch `get_process_pp()`, which controls both pion emission and proton cooling.");
	am3.def("get_process_pp_emission_pi0_into_cascade", &AM3::get_process_pp_emission_pi0_into_cascade, "Check the current value of the switch set with the function set_process_pp_emission_pi0_into_cascade.\nSee `set_process_pp_emission_pi0_into_cascade`.");

	// Optimisation

	// IC
	am3.def("get_optimize_compton_target_emax", &AM3::get_optimize_compton_target_emax, 
		"Get current value of the Compton radiation kernel optimisation parameter set with `set_optimize_compton_target_emax` (see function documentation)");
	am3.def("get_optimize_compton_emission_emin", &AM3::get_optimize_compton_emission_emin, 
		"Get current value of the Compton radiation kernel optimisation parameter set with `set_optimize_compton_emission_emin` (see function documentation)");
	am3.def("get_optimize_compton_target_grid", &AM3::get_optimize_compton_target_grid, 
		"Get current value of the Compton radiation kernel optimisation parameter set with `set_optimize_compton_target_grid` (see function documentation)");
	am3.def("get_optimize_compton_emission_grid", &AM3::get_optimize_compton_emission_grid, 
		"Get current value of the Compton radiation kernel optimisation parameter set with `set_optimize_compton_emission_grid` (see function documentation)");
	// Photon annihilation
	am3.def("get_optimize_annihilation_pair_emission", &AM3::get_optimize_annihilation_pair_emission, "Get current value of optimization parameter set with `set_optimize_annihilation_pair_emission` (see function documentation)"); 	
	am3.def("get_optimize_bethe_heitler_target_photon_max", &AM3::get_optimize_bethe_heitler_target_photon_max, "Get current value of optimization parameter set with `set_optimize_bethe_heitler_target_photon_max` (see function documentation)"); 	
	// Bethe-Heitler
	am3.def("get_optimize_bethe_heitler_outgoing_pairs_grid", &AM3::get_optimize_bethe_heitler_outgoing_pairs_grid, "Get current value of optimization parameter set with `set_optimize_bethe_heitler_outgoing_pairs_grid` (see function documentation)"); 
	am3.def("get_optimize_bethe_heitler_incoming_protons_min", &AM3::get_optimize_bethe_heitler_incoming_protons_min, "Get current value of optimization parameter set with `set_optimize_bethe_heitler_incoming_protons_min` (see function documentation)"); 
	am3.def("get_optimize_bethe_heitler_target_photon_max", &AM3::get_optimize_bethe_heitler_target_photon_max, "Get current value of optimization parameter set with `set_optimize_bethe_heitler_target_photon_max` (see function documentation)"); 
	// Photo-pion
	am3.def("get_optimize_photopion_target_photon_grid", &AM3::get_optimize_photopion_target_photon_grid, "Get current value of optimization parameter set with `set_optimize_photopion_target_photon_grid` (see function documentation)"); 
	am3.def("get_optimize_photopion_target_photon_max", &AM3::get_optimize_photopion_target_photon_max, "Get current value of optimization parameter set with `set_optimize_photopion_target_photon_max` (see function documentation)"); 
	

	// Proton-proton specifications
	am3.def("get_pp_model_charged_pions", &AM3::get_pp_model_charged_pions, "Get current value of model parameter set with `set_pp_model_charged_pions` (see function documentation)");
	am3.def("get_pp_model_neutral_pions", &AM3::get_pp_model_neutral_pions, "Get current value of model parameter set with `set_pp_model_neutral_pions` (see function documentation)");
	am3.def("get_pp_transition_energy_to_delta_approx", &AM3::get_pp_transition_energy_to_delta_approx, "Get current value of optimization parameter set with `set_pp_transition_energy_to_delta_approx` (see function documentation)");

	// Solver
	am3.def("get_solver_threshold_cool_dom", &AM3::get_solver_threshold_cool_dom, "Get current value of threshold parameter set with `set_solver_threshold_cool_dom` (see function documentation).\nDefault:  1e-2");
	am3.def("get_solver_threshold_esc_dom", &AM3::get_solver_threshold_esc_dom, "Get current value of threshold parameter set with `set_solver_threshold_esc_dom` (see function documentation).\nDefault:  1e-2");
	am3.def("get_solver_threshold_matrix", &AM3::get_solver_threshold_matrix, "Get current value of threshold parameter set with `set_solver_threshold_matrix` (see function documentation).\nDefault:  100");
	am3.def("get_solver_simpleqintegration", &AM3::get_solver_simpleqintegration, "Get current value of switch set with `set_solver_simpleqintegration` (see function documentation).\nDefault: 0");


	// Setters

	am3.def("set_estimate_max_energies", &AM3::set_estimate_max_energies, "Self-consistently calculate the maximum energies of electrons and protons based on interaction vs. acceleration timescales.\nThis action resets injection of electrons and protons and therefore overrides previously defined injection.\nSet to 0 (off) / 1 (on)");

	am3.def("set_process_parse_sed", &AM3::set_process_parse_sed, "Keep track of photons from different processes separately.\nThis can be used for debugging and plotting, while for efficiency it should be turned off.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_hadronic", &AM3::set_process_hadronic, "Include or exclude hadronic processes.\nSetting to zero turns off all switches belonging to protons, pions and muons, while \nSet to 0 (turn off hadronics) / 1 (include hadronics)"); // 0 = running leptonic simulation only, ignoring all hadronic processses
	am3.def("set_process_merge_positrons_into_electrons", &AM3::set_process_merge_positrons_into_electrons, "Add up positron and electron densities in the same array, or keep track of them in separate arrays.\nTurning this on leads to a small improvement in performance.\nIf on, the added densities of eletrons and positrons can be checked with get_pairs().\nSet to 0 (calculate electrons and positrons separately) / 1 (combine both into electron array)");

	
	am3.def("set_process_escape", &AM3::set_process_escape, "Include or exclude physical escape from the region.\nIf on, the escape timescale is determined either by the energy-independent escape timescale (see `set_escape_timescale`) or the energy-dependent escape timescale defined individually for each particle species (see `set_t_<particle>_escape`).\nSet to 0 (off) / 1 (on)");
	// Expansion-related
	am3.def("set_process_expansion", &AM3::set_process_expansion, "Include or exclude time-dependent dilution of the particle densities due to volume expansion.\nThe expansion rate is given by 1/am3.get_expansion_timescale().\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_adiabatic_cooling", &AM3::set_process_adiabatic_cooling, "Include adiabatic cooling of charged particles due to expansion.\nThe cooling rate depends on the value of am3.get_expansion_timescale().\nSet to 0 (off) / 1 (on)");
	// Synchrotron
	am3.def("set_process_electron_syn", &AM3::set_process_electron_syn, "Master switch for electron/positron synchrotron.\nSet to 0 (turn off electron/positron synchrotron emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_electron_syn_emission", &AM3::set_process_electron_syn_emission, "Include or exclude electron/positron synchrotron emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_electron_syn_cooling", &AM3::set_process_electron_syn_cooling, "Include or exclude electron/positron synchrotron cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_ssa", &AM3::set_process_ssa, "Include or exclude synchrotron self-absorption by electrons and positrons.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_proton_syn", &AM3::set_process_proton_syn, "Master switch for proton synchrotron.\nSet to 0 (turn off proton synchrotron emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_proton_syn_emission", &AM3::set_process_proton_syn_emission, "Include proton synchrotron emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_proton_syn_cooling", &AM3::set_process_proton_syn_cooling, "Include proton synchrotron cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_muon_syn", &AM3::set_process_muon_syn, "Master switch for muon synchrotron.\nSet to 0 (turn off muon synchrotron emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_muon_syn_emission", &AM3::set_process_muon_syn_emission, "Include muon synchrotron emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_muon_syn_cooling", &AM3::set_process_muon_syn_cooling, "Include muon synchrotron cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pion_syn", &AM3::set_process_pion_syn, "Master switch for pion synchrotron.\nSet to 0 (turn off pion synchrotron emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_pion_syn_emission", &AM3::set_process_pion_syn_emission, "Include pion synchrotron emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pion_syn_cooling", &AM3::set_process_pion_syn_cooling, "Include pion synchrotron cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_quantum_syn", &AM3::set_process_quantum_syn, "Include quantum regime for synchrotron emission from electrons and positrons.\nThis effect is relevant for strong enough magnetic fields, when the electron recoil becomes significant, parallel to the Klein-Nishina regime of inverse Compton. Turning it off leads to an improvement in performance.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_quantum_syn_cooling", &AM3::set_process_quantum_syn_cooling, "Include quantum regime for synchrotron cooling of all charged particles.\nSet to 0 (off) / 1 (on)");
	
	// Inverse Compton
	am3.def("set_process_electron_compton", &AM3::set_process_electron_compton, "Master switch for electron/positron inverse Compton emission and cooling.\nSet to 0 (turn off electron/positron inverse Compton emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_electron_compton_emission", &AM3::set_process_electron_compton_emission, "Include electron/positron inverse Compton emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_electron_compton_cooling", &AM3::set_process_electron_compton_cooling, "Include electron/positron inverse Compton cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_proton_compton", &AM3::set_process_proton_compton, "Master switch for proton inverse Compton.\nSet to 0 (turn off proton inverse Compton emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_proton_compton_emission", &AM3::set_process_proton_compton_emission, "Include proton inverse Compton emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_proton_compton_cooling", &AM3::set_process_proton_compton_cooling, "Include proton inverse Compton cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pion_compton", &AM3::set_process_pion_compton, "Master switch for pion inverse Compton.\nSet to 0 (turn off pion inverse Compton emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_pion_compton_emission", &AM3::set_process_pion_compton_emission, "Include pion inverse Compton emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pion_compton_cooling", &AM3::set_process_pion_compton_cooling, "Include pion inverse Compton cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_muon_compton", &AM3::set_process_muon_compton, "Master switch for muon inverse Compton.\nSet to 0 (turn off muon inverse Compton emission and cooling) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_muon_compton_emission", &AM3::set_process_muon_compton_emission, "Include muon inverse Compton emission.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_muon_compton_cooling", &AM3::set_process_muon_compton_cooling, "Include muon inverse Compton cooling.\nSet to 0 (off) / 1 (on)");
	// Direct Compton scattering (energy transfer from photons to pairs). Typically subdominant
	// when the energy of the cosmic-ray electrons is much larger than the target photons
	am3.def("set_process_compton_photon_energy_loss", &AM3::set_process_compton_photon_energy_loss, "Include photon energy losses due to electron/positron scattering. As opposed to inverse Compton, this is the 'regular' Compton scattering where the photons transfer energy to the electrons and positrons.\nSet to 0 (off) / 1 (on)");

	
	// Secondary decays
	am3.def("set_process_pion_decay", &AM3::set_process_pion_decay, "Include pion decay.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_muon_decay", &AM3::set_process_muon_decay, "Include muon decay.\nSet to 0 (off) / 1 (on)");

	// Photon-photon pair production
	am3.def("set_process_annihilation", &AM3::set_process_annihilation, "Master switch for photon-photon annihilation and resulting pair production (gamma gamma-> e+ e-). \nSet to 0 (turn off pair emission and photon attenuation due to this process) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_annihilation_cooling", &AM3::set_process_annihilation_cooling, "Include the photon disappearance term due to photon-photon interactions.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_annihilation_pair_emission", &AM3::set_process_annihilation_pair_emission, "Include injection of electron/positron pairs due to photon-photon interactions.\nSet to 0 (off) / 1 (on)");

	// Bethe-Heitler
	am3.def("set_process_bethe_heitler", &AM3::set_process_bethe_heitler, "Master switch for Bethe-Heitler pair production (p gamma-> p e+ e-).\nSet to 0 (turn off both pair emission and proton cooling due to this process) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_bethe_heitler_cooling", &AM3::set_process_bethe_heitler_cooling, "Include Bethe-Heitler proton cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_bethe_heitler_emission", &AM3::set_process_bethe_heitler_emission, "Include Bethe-Heitler pair production.\nSet to 0 (off) / 1 (on)");

	// Photo-pion
	am3.def("set_process_photopion", &AM3::set_process_photopion, "Master switch for photopion production.\nSet to 0 (turn off both pion emission and proton cooling due to this process) / 1 (turn both on; can be switched off individually with respective switches");
	am3.def("set_process_photopion_emission", &AM3::set_process_photopion_emission, "Include photopion pion production.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_photopion_cooling", &AM3::set_process_photopion_cooling, "Include photopion proton cooling.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_photopion_photon_loss", &AM3::set_process_photopion_photon_loss, "Include photon loss term due to photopion interactions.\nThis is a high precision term, often negligible, and can often be switched off to improve performance.\nSet to 0 (off) / 1 (on)");

	// Proton-proton
	am3.def("set_process_pp", &AM3::set_process_pp, "Master switch for proton-proton interactions.\nSet to 0 (turn off both pion production and proton cooling due to this process) / 1 (turn both on; can be switched off individually with respective switches)");
	am3.def("set_process_pp_cooling", &AM3::set_process_pp_cooling, "Include proton cooling from proton-proton interactions.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pp_emission", &AM3::set_process_pp_emission, "Include pion production from proton-proton interactions.\nSet to 0 (off) / 1 (on)");
	am3.def("set_process_pp_emission_pi0_into_cascade", &AM3::set_process_pp_emission_pi0_into_cascade, "Include pp-> pi0-> gamma gamma.\nSet to 0 (use same treatment as for photopion) / 1 (use Kaafexhiu et al. 2014 treatment with direct kernel from protons)");

	// Optimisation

	// IC
	am3.def("set_optimize_compton_target_emax", &AM3::set_optimize_compton_target_emax, 
		"For optimization of electron/positron inverse Compton radiation kernel: max. target photon energy.\nThis parameter is only used when set_lep_optimizer_on is turned on.\nDefault: 1MeV (approx. m_e c^2)");
	am3.def("set_optimize_compton_emission_emin", &AM3::set_optimize_compton_emission_emin, 
		"For optimization of electron/positron inverse Compton radiation kernel: min. out. photon energy to include in IC calculation.\nThis parameter is only used when set_lep_optimizer_on is turned on.\nDefault: 1e-3 eV");
	am3.def("set_optimize_compton_target_grid", &AM3::set_optimize_compton_target_grid, 
		"For optimization of electron/positron inverse Compton radiation kernel: 0=full target grid, 1=every 2nd target grid point.\nThis parameter is only used when set_lep_optimizer_on is turned on.");
	am3.def("set_optimize_compton_emission_grid", &AM3::set_optimize_compton_emission_grid, 
		"For optimization of electron/positron inverse Compton radiation kernel: 0=full photon out grid, 1=every 2nd photon grid point + interpolation.\nThis parameter is only used when set_lep_optimizer_on is turned on.");
	// Photon annihilation
	am3.def("set_optimize_annihilation_pair_emission", &AM3::set_optimize_annihilation_pair_emission, "Switch to use 14-bin approx. for kernel of injection of lepton pairs due to gamma gamma pair annihilation: set to 0/1 (off/on)"); 	
	am3.def("set_optimize_bethe_heitler_target_photon_max", &AM3::set_optimize_bethe_heitler_target_photon_max, "optimisation of full kernel of injection of lepton pairs due to gamma gamma pair annihilation: factor above threshold energy where to stop kernel\nThis parameter is only used when set_had_optimizer_on is tuned on.\nDefault: 1e6"); 
	// Bethe-Heitler
	am3.def("set_optimize_bethe_heitler_outgoing_pairs_grid", &AM3::set_optimize_bethe_heitler_outgoing_pairs_grid, "For fast version of Bethe-Heitler e-production: 0=full electrons and positrons out grid, 1=every 2nd electrons and positrons grid point + interpolation\nThis parameter is only used when set_had_optimizer_on is tuned on."); 
	am3.def("set_optimize_bethe_heitler_incoming_protons_min", &AM3::set_optimize_bethe_heitler_incoming_protons_min, "For fast version of Bethe-Heitler e-production: min. target proton energy\nThis parameter is only used when set_had_optimizer_on is tuned on.\nDefault: 1 GeV"); 
	am3.def("set_optimize_bethe_heitler_target_photon_max", &AM3::set_optimize_bethe_heitler_target_photon_max, "For fast version of Bethe-Heitler e-production: max. target photon energy\nThis parameter is only used when set_had_optimizer_on is tuned on.\nDefault: 1 MeV (approx. m_e c^2)"); 
	// Photo-pion
	am3.def("set_optimize_photopion_target_photon_grid", &AM3::set_optimize_photopion_target_photon_grid, "For fast version of p-gamma pion-production:  0=full target grid, 1=every 2nd target grid point"); 
	am3.def("set_optimize_photopion_target_photon_max", &AM3::set_optimize_photopion_target_photon_max, "For fast version of p-gamma pion-production:  max. target photon energy.\nDefault: 1 MeV (approx. m_e c^2)"); 
	

	// Proton-proton specifications
	am3.def("set_pp_model_charged_pions", &AM3::set_pp_model_charged_pions, "Model used for the parameterization of charged pions from pp interactions.\nSet to 0 (SIBYLL) / 1 (QGSJET).\nDefault: 0");
	am3.def("set_pp_model_neutral_pions", &AM3::set_pp_model_neutral_pions, "Model used for the parameterization of neutral pions from pp interactions.\n\nSet to 0 (SIBYLL) / 1 (QGSJET) / 2 (Geant4) / 3 (Pythia8)\n\nDeafult: 0");
	am3.def("set_pp_transition_energy_to_delta_approx", &AM3::set_pp_transition_energy_to_delta_approx, "Energy below which the delta approximation is used [eV].\nDefault: 1e11");

	// Solver
	am3.def("set_solver_threshold_cool_dom", &AM3::set_solver_threshold_cool_dom, "Threshold level of the fraction between the escape and cooling terms below which cooling is ignored.\nDefault:  1e-2");
	am3.def("set_solver_threshold_esc_dom", &AM3::set_solver_threshold_esc_dom, "Threshold level of the fraction between the cooling and cooling terms below which escape is ignored.\nDefault:  1e-2");
	am3.def("set_solver_threshold_matrix", &AM3::set_solver_threshold_matrix, "Threshold level of the fraction between the threshold_matrix/A and dt/dx below which we switch to analytic step in the following time step.\nDefault:  100");
	am3.def("set_solver_simpleqintegration", &AM3::set_solver_simpleqintegration, "Switch for a simpler and more robust version of the source term integral in the semianalytical solver.\nSet to 0 (off) / 1 (on).\nDefault:  0");


	// #########################################################################
	// functions to get/set physical parameters

	// Retrieve current simulation parameters
	am3.def("get_mag_field", &AM3::get_mag_field, "Get current value of magnetic field strength [gauss].");
	am3.def("get_solver_time_step", &AM3::get_solver_time_step, "Get current time step size of the numerical solver [s].");
	am3.def("get_escape_timescale", &AM3::get_escape_timescale, "Get current timescale for escape [s]. The actual escape timescape of each particle species will be set to this timescale divided by an individual escape factor.");
	am3.def("get_pp_target_proton_density", &AM3::get_pp_target_proton_density, "Get current density of target protons for pp interactions [cm-3].");
	am3.def("get_expansion_timescale", &AM3::get_expansion_timescale, "Get current expansion timescale of the region, V/(dV/dt) [s]. This leads to an energy-independent energy loss term for all charged particles with the same timescale.");
	am3.def("get_powerlaw_injection_parameters_electrons", &AM3::get_powerlaw_injection_parameters_electrons, "Get tuple with current parameters of the template power-law injection of electrons: luminosity, minimum energy, break energy, maximum energy, spectral index below the break, and spectral index above the break.");
	am3.def("get_powerlaw_injection_parameters_protons", &AM3::get_powerlaw_injection_parameters_protons, "Get tuple with current parameters of the template power-law injection of protons: luminosity, minimum energy, break energy, maximum energy, spectral index below the break, and spectral index above the break.");
	
	am3.def("get_electron_accel_factor", &AM3::get_electron_accel_factor, "Fraction of Larmor radius for electron acc. timescale, 1/acceleration efficiency");
	am3.def("get_proton_accel_factor", &AM3::get_proton_accel_factor, "Fraction of Larmor radius for proton acc. timescale, 1/acceleration efficiency");


	// Set simulation parameters
	am3.def("set_mag_field", &AM3::set_mag_field, "Set comoving magnetic field strength [gauss].\nDefault: 0.01");
	am3.def("set_solver_time_step", &AM3::set_solver_time_step, "Set timestep of the numerical solver [s]. For very optically thick environments where max rate >> 100 * escape rate, it is advised to test lower time step values to make sure there are no hardness-related imprecisions in the result.\nDefault: 0.01 * escape_timescale");
	am3.def("set_escape_timescale", &AM3::set_escape_timescale, "Set timescale for escape, generally the light-crossing time of the region [s].\nThe actual escape timescape of each particle species will be set to this timescale divided by an individual escape factor.\nDefault: 1e6.");
	am3.def("set_pp_target_proton_density", &AM3::set_pp_target_proton_density, "Set density of target protons for pp interactions [cm-3].\\nDefault: 0.0");
	am3.def("set_expansion_timescale", &AM3::set_expansion_timescale, "Set expansion timescale of the region, V/(dV/dt) [s]. This leads to an energy-independent energy loss term for all charged particles with the same timescale.\nDefault: same value as `escape_timescale`.\nDefault:  1e6");
	am3.def("set_powerlaw_injection_parameters_electrons", &AM3::set_powerlaw_injection_parameters_electrons, "Set parameters of the power-law injection of electrons.\nParams: region volume [cm-3], injection luminosity [erg/s], minimum energy [eV], break energy [eV], maximum energy [eV], spectral index below the break, spectral index above the break, and exponential cutoff steepness.\nDefault: 1.13e50, 0.0, 1e7, 1e7, 1e13, 2.0, 2.0, 1.0");
	am3.def("set_powerlaw_injection_parameters_protons", &AM3::set_powerlaw_injection_parameters_protons, "Set parameters of the power-law injection of protons.\nParams: region volume [cm-3], injection luminosity [erg/s], minimum energy [eV], break energy [eV], maximum energy [eV], spectral index below the break, spectral index above the break, and exponential cutoff steepness.\nDefault: 1.13e50, 0.0, 1e10, 1e10, 1e15, 2.0, 2.0, 1.0");
	
	am3.def("set_electron_accel_factor", &AM3::set_electron_accel_factor, "Inverse of acceleration efficiency used when calculating self-consistently the maximum electron energy [fraction of electron Larmor radius].\nThis is only used when set_estimate_max_energies has been tuned on.");
	am3.def("set_proton_accel_factor", &AM3::set_proton_accel_factor, "Inverse of acceleration efficiency used when calculating self-consistently the maximum proton energy [fraction of proton Larmor radius].\nThis is only used when set_estimate_max_energies has been tuned on.");




	// #########################################################################
	// functions related to the energy grids

	// Retrieve energy grids
	am3.def("get_egrid_lep", GET_ARGS_VEC(AM3, get_egrid_lep, double), "Get array with electron and positron energy grid [eV].");
	am3.def("get_egrid_photons", GET_ARGS_VEC(AM3, get_egrid_photons, double), "Get array with photon energy grid [eV].");
	am3.def("get_egrid_had", GET_ARGS_VEC(AM3, get_egrid_had, double), "Get array with energy grid for protons, pions, and muons [eV].");
	am3.def("get_egrid_neutrinos", GET_ARGS_VEC(AM3, get_egrid_neutrinos, double), "Get array with neutrino energy grid [eV].");

	am3.def("get_grid_size_lep", &AM3::get_grid_size_lep, "Get grid size (number of bins) of electron/positron energy grid");
	am3.def("get_grid_size_photons", &AM3::get_grid_size_photons, "Get grid size (number of bins) of photon energy grid");
	am3.def("get_grid_size_had", &AM3::get_grid_size_had, "Get grid size (number of bins) of proton, pion, and muon energy grid");
	am3.def("get_grid_size_neutrinos", &AM3::get_grid_size_neutrinos, "Get Grid size (number of bins) of neutrino energy grid");
	
	// Conversions from energy to particle energy grid index
	am3.def("eV_to_lep_grid_index", &AM3::eV_to_lep_grid_index, "Convert energy [eV] to electron energy grid array index");
	am3.def("eV_to_photon_grid_index", &AM3::eV_to_photon_grid_index, "Convert energy [eV] to photon energy grid array index");
	am3.def("eV_to_had_grid_index", &AM3::eV_to_had_grid_index, "Convert energy [eV] to hadronic energy grid array index");
	am3.def("eV_to_neutrino_grid_index", &AM3::eV_to_neutrino_grid_index, "Convert energy [eV] to neutrino energy grid array index");

	am3.def("get_log_energy_spacing", &AM3::get_log_energy_spacing, "Get the energy grid spacing (base e)");
	am3.def("update_energy_grid", &AM3::update_energy_grid, "update energy grid. Requires Reinitialisation of kernels.\nParams: min. photon energy [eV], min. neutrino energy [eV], max. energy for all particles [eV]");


	// #########################################################################
	// functions to get/set the current particles densities

	// Retrieve current particle densities
	am3.def("get_protons", GET_ARGS_VEC(AM3, get_protons, double), "Get array with the current values of EdN_dEdV [1/cm³] for protons");
	am3.def("get_neutrons", GET_ARGS_VEC(AM3, get_neutrons, double), "Get array with the current values of EdN_dEdV [1/cm³] for neutrons");

	am3.def("get_pions", GET_ARGS_VEC(AM3, get_pions, double), "Get array with EdN_dEdV [1/cm³] of all charged pions, both positive and negative");
	am3.def("get_pion_plus", GET_ARGS_VEC(AM3, get_pion_plus, double), "Get array with EdN_dEdV [1/cm³] of positive pions");
	am3.def("get_pion_minus", GET_ARGS_VEC(AM3, get_pion_minus, double), "Get array with EdN_dEdV [1/cm³] of negative pions");
	// components
	am3.def("get_pions_photopion", GET_ARGS_VEC(AM3, get_pions_photopion, double), "Get array with EdN_dEdV [1/cm³] of all charged photo-pion pions, both positive and negative");
	am3.def("get_pion_plus_photopion", GET_ARGS_VEC(AM3, get_pion_plus_photopion, double), "Get array with EdN_dEdV [1/cm³] of positive photo-pion pions");
	am3.def("get_pion_minus_photopion", GET_ARGS_VEC(AM3, get_pion_minus_photopion, double), "Get array with EdN_dEdV [1/cm³] of negative photo-pion pions");
	am3.def("get_pions_proton_proton", GET_ARGS_VEC(AM3, get_pions_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of all charged proton-proton pions, both positive and negative");
	am3.def("get_pion_plus_proton_proton", GET_ARGS_VEC(AM3, get_pion_plus_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of positive proton-proton pions");
	am3.def("get_pion_minus_proton_proton", GET_ARGS_VEC(AM3, get_pion_minus_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of negative proton-proton pions");

	am3.def("get_muons", GET_ARGS_VEC(AM3, get_muons, double), "Get array with EdN_dEdV [1/cm³] of all muons");
	am3.def("get_mu_minus_left", GET_ARGS_VEC(AM3, get_mu_minus_left, double), "Get array with EdN_dEdV [1/cm³] of left-handed negative muons");
	am3.def("get_mu_minus_right", GET_ARGS_VEC(AM3, get_mu_minus_right, double), "Get array with EdN_dEdV [1/cm³] of right-handed negative muons");
	am3.def("get_mu_plus_left", GET_ARGS_VEC(AM3, get_mu_plus_left, double), "Get array with EdN_dEdV [1/cm³] of left-handed positive muons");
	am3.def("get_mu_plus_right", GET_ARGS_VEC(AM3, get_mu_plus_right, double), "Get array with EdN_dEdV [1/cm³] of right-handed positive muons");

	am3.def("get_muons_photopion", GET_ARGS_VEC(AM3, get_muons_photopion, double), "Get array with EdN_dEdV [1/cm³] of all photopion produced muons");
	am3.def("get_mu_minus_left_photopion", GET_ARGS_VEC(AM3, get_mu_minus_left_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced left-handed negative muons");
	am3.def("get_mu_minus_right_photopion", GET_ARGS_VEC(AM3, get_mu_minus_right_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced right-handed negative muons");
	am3.def("get_mu_plus_left_photopion", GET_ARGS_VEC(AM3, get_mu_plus_left_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced left-handed positive muons");
	am3.def("get_mu_plus_right_photopion", GET_ARGS_VEC(AM3, get_mu_plus_right_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced right-handed positive muons");

	am3.def("get_muons_proton_proton", GET_ARGS_VEC(AM3, get_muons_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of all proton-proton produced muons");
	am3.def("get_mu_minus_left_proton_proton", GET_ARGS_VEC(AM3, get_mu_minus_left_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced left-handed negative muons");
	am3.def("get_mu_minus_right_proton_proton", GET_ARGS_VEC(AM3, get_mu_minus_right_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced right-handed negative muons");
	am3.def("get_mu_plus_left_proton_proton", GET_ARGS_VEC(AM3, get_mu_plus_left_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced left-handed positive muons");
	am3.def("get_mu_plus_right_proton_proton", GET_ARGS_VEC(AM3, get_mu_plus_right_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced right-handed positive muons");

	am3.def("get_neutrinos", GET_ARGS_VEC(AM3, get_neutrinos, double), "Get array with EdN_dEdV [1/cm³] of neutrinos and anti-neutrinos of all flavors");
	am3.def("get_electron_neutrinos", GET_ARGS_VEC(AM3, get_electron_neutrinos, double), "Get array with EdN_dEdV [1/cm³] of electron-flavored neutrinos");
	am3.def("get_electron_anti_neutrinos", GET_ARGS_VEC(AM3, get_electron_anti_neutrinos, double), "Get array with EdN_dEdV [1/cm³] of electron-flavored anti neutrinos");
	am3.def("get_muon_neutrinos", GET_ARGS_VEC(AM3, get_muon_neutrinos, double), "Get array with EdN_dEdV [1/cm³] of muon-flavored neutrinos");
	am3.def("get_muon_anti_neutrinos", GET_ARGS_VEC(AM3, get_muon_anti_neutrinos, double), "Get array with EdN_dEdV [1/cm³] of muon-flavored anti neutrinos");

	am3.def("get_neutrinos_photopion", GET_ARGS_VEC(AM3, get_neutrinos_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced neutrinos and anti-neutrinos of all flavors");
	am3.def("get_electron_neutrinos_photopion", GET_ARGS_VEC(AM3, get_electron_neutrinos_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced electron-flavored neutrinos");
	am3.def("get_electron_anti_neutrinos_photopion", GET_ARGS_VEC(AM3, get_electron_anti_neutrinos_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced electron-flavored anti neutrinos");
	am3.def("get_muon_neutrinos_photopion", GET_ARGS_VEC(AM3, get_muon_neutrinos_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced muon-flavored neutrinos");
	am3.def("get_muon_anti_neutrinos_photopion", GET_ARGS_VEC(AM3, get_muon_anti_neutrinos_photopion, double), "Get array with EdN_dEdV [1/cm³] of photopion produced muon-flavored anti neutrinos");

	am3.def("get_neutrinos_proton_proton", GET_ARGS_VEC(AM3, get_neutrinos_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced neutrinos and anti-neutrinos of all flavors");
	am3.def("get_electron_neutrinos_proton_proton", GET_ARGS_VEC(AM3, get_electron_neutrinos_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced electron-flavored neutrinos");
	am3.def("get_electron_anti_neutrinos_proton_proton", GET_ARGS_VEC(AM3, get_electron_anti_neutrinos_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced electron-flavored anti neutrinos");
	am3.def("get_muon_neutrinos_proton_proton", GET_ARGS_VEC(AM3, get_muon_neutrinos_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced muon-flavored neutrinos");
	am3.def("get_muon_anti_neutrinos_proton_proton", GET_ARGS_VEC(AM3, get_muon_anti_neutrinos_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of proton-proton produced muon-flavored anti neutrinos");

	am3.def("get_electrons", GET_ARGS_VEC(AM3, get_electrons, double), "Get array with the current values of EdN_dEdV [1/cm³] for electrons.\nIf `get_process_merge_positrons_into_electrons() == 1`, this array will not be updated; the densities of electrons and positrons can only be checked via get_pairs().");
	am3.def("get_positrons", GET_ARGS_VEC(AM3, get_positrons, double), "Get array with the current values of EdN_dEdV [1/cm³] for positrons.\nIf `get_process_merge_positrons_into_electrons() == 1`, this array will not be updated; the densities of electrons and positrons can only be checked via get_pairs().");
	am3.def("get_pairs", GET_ARGS_VEC(AM3, get_pairs, double), "Get array with the current values of EdN_dEdV [1/cm³] for electrons and positrons.");
	am3.def("get_pairs_injected", GET_ARGS_VEC(AM3, get_pairs_injected, double), "Get array with the current values of EdN_dEdV [1/cm³] for externally injected electrons and positrons");
	am3.def("get_pairs_annihilation", GET_ARGS_VEC(AM3, get_pairs_annihilation, double), "Get array with the current values of EdN_dEdV [1/cm³] for pair produced electrons and positrons");
	am3.def("get_pairs_bethe_heitler", GET_ARGS_VEC(AM3, get_pairs_bethe_heitler, double), "Get array with the current values of EdN_dEdV [1/cm³] for Bethe-Heitler produced electrons and positrons");
	am3.def("get_pairs_photopion", GET_ARGS_VEC(AM3, get_pairs_photopion, double), "Get array with the current values of EdN_dEdV [1/cm³] for photopion produced electrons and positrons");
	am3.def("get_pairs_proton_proton", GET_ARGS_VEC(AM3, get_pairs_proton_proton, double), "Get array with the current values of EdN_dEdV [1/cm³] for proton-proton produced electrons and positrons");

	am3.def("get_photons", GET_ARGS_VEC(AM3, get_photons, double), "Get array with EdN_dEdV [1/cm³] of all photons");
	am3.def("get_photons_except_injected", GET_ARGS_VEC(AM3, get_photons_except_injected, double), "Get array with EdN_dEdV [1/cm³] of all photons except those externally injected. This correponds to all photons self-consistently emitted by other particles");
	// primary electrons
	am3.def("get_photons_injected_electrons_syn", GET_ARGS_VEC(AM3, get_photons_injected_electrons_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from externally injected electrons");
	am3.def("get_photons_injected_electrons_compton", GET_ARGS_VEC(AM3, get_photons_injected_electrons_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from externally injected electrons");
	am3.def("get_photons_injected_electrons_syn_compton", GET_ARGS_VEC(AM3, get_photons_injected_electrons_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from externally injected electrons");
	// gamma-gamma produced pairs
	am3.def("get_photons_annihilation_pairs_syn", GET_ARGS_VEC(AM3, get_photons_annihilation_pairs_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from pairs from photon annihilation");
	am3.def("get_photons_annihilation_pairs_compton", GET_ARGS_VEC(AM3, get_photons_annihilation_pairs_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from pairs from photon annihilation");
	am3.def("get_photons_annihilation_pairs_syn_compton", GET_ARGS_VEC(AM3, get_photons_annihilation_pairs_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from pairs from photon annihilation");
	// BH produced pairs
	am3.def("get_photons_bethe_heitler_pairs_syn", GET_ARGS_VEC(AM3, get_photons_bethe_heitler_pairs_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from pairs from the Bethe-Heitler process");
	am3.def("get_photons_bethe_heitler_pairs_compton", GET_ARGS_VEC(AM3, get_photons_bethe_heitler_pairs_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from pairs from the Bethe-Heitler process");
	am3.def("get_photons_bethe_heitler_pairs_syn_compton", GET_ARGS_VEC(AM3, get_photons_bethe_heitler_pairs_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from pairs from the Bethe-Heitler process");
	// photo-pion produced pairs
	am3.def("get_photons_photo_pion_pairs_syn", GET_ARGS_VEC(AM3, get_photons_photo_pion_pairs_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from pairs from photopion prduction");
	am3.def("get_photons_photo_pion_pairs_compton", GET_ARGS_VEC(AM3, get_photons_photo_pion_pairs_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from pairs from photopion prduction");
	am3.def("get_photons_photo_pion_pairs_syn_compton", GET_ARGS_VEC(AM3, get_photons_photo_pion_pairs_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from pairs from photopion prduction");
	// proton-proton produced pairs
	am3.def("get_photons_proton_proton_pairs_syn", GET_ARGS_VEC(AM3, get_photons_proton_proton_pairs_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from pairs from photopion prduction");
	am3.def("get_photons_proton_proton_pairs_compton", GET_ARGS_VEC(AM3, get_photons_proton_proton_pairs_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from pairs from photopion prduction");
	am3.def("get_photons_proton_proton_pairs_syn_compton", GET_ARGS_VEC(AM3, get_photons_proton_proton_pairs_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from pairs from photopion prduction");
	// protons
	am3.def("get_photons_protons_syn", GET_ARGS_VEC(AM3, get_photons_protons_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from protons");
	am3.def("get_photons_protons_compton", GET_ARGS_VEC(AM3, get_photons_protons_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from protons");
	am3.def("get_photons_protons_syn_compton", GET_ARGS_VEC(AM3, get_photons_protons_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from protons");
	// pions
	am3.def("get_photons_pions_syn", GET_ARGS_VEC(AM3, get_photons_pions_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from pions");
	am3.def("get_photons_pions_compton", GET_ARGS_VEC(AM3, get_photons_pions_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from pions");
	am3.def("get_photons_pions_syn_compton", GET_ARGS_VEC(AM3, get_photons_pions_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from pions");
	// muons
	am3.def("get_photons_muons_syn", GET_ARGS_VEC(AM3, get_photons_muons_syn, double), "Get array with EdN_dEdV [1/cm³] of synchrotron photons from muons");
	am3.def("get_photons_muons_compton", GET_ARGS_VEC(AM3, get_photons_muons_compton, double), "Get array with EdN_dEdV [1/cm³] of IC photons from muons");
	am3.def("get_photons_muons_syn_compton", GET_ARGS_VEC(AM3, get_photons_muons_syn_compton, double), "Get array with EdN_dEdV [1/cm³] of synchrotorn and inverse Compton photons from muons");
	// pi0 decays
	am3.def("get_photons_pi0_decay", GET_ARGS_VEC(AM3, get_photons_pi0_decay, double), "Get array with EdN_dEdV [1/cm³] of photons from pi0 decays");
	am3.def("get_photons_pi0_decay_photopion", GET_ARGS_VEC(AM3, get_photons_pi0_decay_photopion, double), "Get array with EdN_dEdV [1/cm³] of photons from photopion-produced pi0 decays");
	am3.def("get_photons_pi0_decay_proton_proton", GET_ARGS_VEC(AM3, get_photons_pi0_decay_proton_proton, double), "Get array with EdN_dEdV [1/cm³] of photons from pp-produced pi0 decays");

	// The set_current_densities functions below do not lead to any new injection terms in the
	// equations, but allow only to manually set the particle densities at the current time step.
	// To create injection terms for different particles (e.g. proton and electron acceleration,
	// external photon fields), please use set_injection_rate functions above.
	am3.def("set_current_densities_protons", SET_ARGS_VEC(AM3, set_current_densities_protons, double), "Manually set current proton array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_neutrons", SET_ARGS_VEC(AM3, set_current_densities_neutrons, double), "Manually set current neutron array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_pion_plus", SET_ARGS_VEC(AM3, set_current_densities_pion_plus, double), "Manually set current pi+ array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_pion_minus", SET_ARGS_VEC(AM3, set_current_densities_pion_minus, double), "Manually set current pi- array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_mu_minus_left", SET_ARGS_VEC(AM3, set_current_densities_mu_minus_left, double), "Manually set current mu- left array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_mu_plus_left", SET_ARGS_VEC(AM3, set_current_densities_mu_plus_left, double), "Manually set current mu+ left array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_mu_minus_right", SET_ARGS_VEC(AM3, set_current_densities_mu_minus_right, double), "Manually set current mu- right array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_mu_plus_right", SET_ARGS_VEC(AM3, set_current_densities_mu_plus_right, double), "Manually set current mu+ right array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_electron_neutrinos", SET_ARGS_VEC(AM3, set_current_densities_electron_neutrinos, double), "Manually set current nu_e array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_electron_anti_neutrinos", SET_ARGS_VEC(AM3, set_current_densities_electron_anti_neutrinos, double), "Manually set current anti-nu_e array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_muon_neutrinos", SET_ARGS_VEC(AM3, set_current_densities_muon_neutrinos, double), "Manually set current nu_mu array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_muon_anti_neutrinos", SET_ARGS_VEC(AM3, set_current_densities_muon_anti_neutrinos, double), "Manually set current antu-nu_mu array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_electrons", SET_ARGS_VEC(AM3, set_current_densities_electrons, double), "Manually set current electron array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_positrons", SET_ARGS_VEC(AM3, set_current_densities_positrons, double), "Manually set current positron array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");
	am3.def("set_current_densities_photons", SET_ARGS_VEC(AM3, set_current_densities_photons, double), "Manually set current photon array [1/cm³].\nThis changes the current densities and does not introduce any injection term.");

	

	// #########################################################################
	// functions to get/set the current injection rates

	// Retrieve current injection rates of the different particle species
	am3.def("get_injection_rate_protons", GET_ARGS_VEC(AM3, get_injection_rate_protons, double), "Get injection rates (EdN_dEdtdV) of protons [1/(cm³s)]");
	am3.def("get_injection_rate_neutrons", GET_ARGS_VEC(AM3, get_injection_rate_neutrons, double), "Get injection rates (EdN_dEdtdV) of neutrons [1/(cm³s)]");
	am3.def("get_injection_rate_pion_plus", GET_ARGS_VEC(AM3, get_injection_rate_pion_plus, double), "Get injection rates (EdN_dEdtdV) of positive pions [1/(cm³s)]");
	am3.def("get_injection_rate_pion_minus", GET_ARGS_VEC(AM3, get_injection_rate_pion_minus, double), "Get injection rates (EdN_dEdtdV) of negative pions [1/(cm³s)]");
	am3.def("get_injection_rate_pi0", GET_ARGS_VEC(AM3, get_injection_rate_pi0, double), "Get injection rates (EdN_dEdtdV) of neutral pions [1/(cm³s)]");
	am3.def("get_injection_rate_mu_minus_left", GET_ARGS_VEC(AM3, get_injection_rate_mu_minus_left, double), "Get injection rates (EdN_dEdtdV) of left-handed negative muons [1/(cm³s)]");
	am3.def("get_injection_rate_mu_plus_left", GET_ARGS_VEC(AM3, get_injection_rate_mu_plus_left, double), "Get injection rates (EdN_dEdtdV) of left-handed poisitive muons [1/(cm³s)]");
	am3.def("get_injection_rate_mu_minus_right", GET_ARGS_VEC(AM3, get_injection_rate_mu_minus_right, double), "Get injection rates (EdN_dEdtdV) of right-handed negative muons [1/(cm³s)]");
	am3.def("get_injection_rate_mu_plus_right", GET_ARGS_VEC(AM3, get_injection_rate_mu_plus_right, double), "Get injection rates (EdN_dEdtdV) of right-handed poisitive muons [1/(cm³s)]");
	am3.def("get_injection_rate_electron_neutrinos", GET_ARGS_VEC(AM3, get_injection_rate_electron_neutrinos, double), "Get injection rates (EdN_dEdtdV) of nu_e [1/(cm³s)]");
	am3.def("get_injection_rate_electron_anti_neutrinos", GET_ARGS_VEC(AM3, get_injection_rate_electron_anti_neutrinos, double), "Get injection rates (EdN_dEdtdV) of anti-nu_e [1/(cm³s)]");
	am3.def("get_injection_rate_muon_neutrinos", GET_ARGS_VEC(AM3, get_injection_rate_muon_neutrinos, double), "Get injection rates (EdN_dEdtdV) of nu_m [1/(cm³s)]");
	am3.def("get_injection_rate_muon_anti_neutrinos", GET_ARGS_VEC(AM3, get_injection_rate_muon_anti_neutrinos, double), "Get injection rates (EdN_dEdtdV) of antu-mu_nu [1/(cm³s)]");
	am3.def("get_injection_rate_electrons", GET_ARGS_VEC(AM3, get_injection_rate_electrons, double), "Get injection rates (EdN_dEdtdV) of electrons [1/(cm³s)]");
	am3.def("get_injection_rate_positrons", GET_ARGS_VEC(AM3, get_injection_rate_positrons, double), "Get injection rates (EdN_dEdtdV) of positrons [1/(cm³s)]");
	am3.def("get_injection_rate_photons", GET_ARGS_VEC(AM3, get_injection_rate_photons, double), "Get injection rates (EdN_dEdtdV) of photons [1/(cm³s)]");


	// Injection terms commonly used to simulate cosmic-ray acceleration and external photon fields
	am3.def("set_injection_rate_electrons", SET_ARGS_VEC(AM3, set_injection_rate_electrons, double), "Set external injection rates of electrons. This also simulates the injection of pre-accelerated electrons [1/(cm³s)]");
	am3.def("set_injection_rate_protons", SET_ARGS_VEC(AM3, set_injection_rate_protons, double), "Set external injection rates of protons. This also simulates the injection of pre-accelerated protons [1/(cm³s)]");
	am3.def("set_injection_rate_photons", SET_ARGS_VEC(AM3, set_injection_rate_photons, double), "Set external injection rates of photons. This also simulates the injection of an external photon field [1/(cm³s)]");
	// Injection of other particle species
	am3.def("set_injection_rate_neutrons", SET_ARGS_VEC(AM3, set_injection_rate_neutrons, double), "Set external injection rates of neutrons [1/(cm³s)]");
	am3.def("set_injection_rate_pion_plus", SET_ARGS_VEC(AM3, set_injection_rate_pion_plus, double), "Set external injection rates of positive pions [1/(cm³s)]");
	am3.def("set_injection_rate_pion_minus", SET_ARGS_VEC(AM3, set_injection_rate_pion_minus, double), "Set external injection rates of negative pions [1/(cm³s)]");
	am3.def("set_injection_rate_pi0", SET_ARGS_VEC(AM3, set_injection_rate_pi0, double), "Set external injection rates of neutral pions [1/(cm³s)]");
	am3.def("set_injection_rate_mu_minus_left", SET_ARGS_VEC(AM3, set_injection_rate_mu_minus_left, double), "Set external injection rates of left-handed negative muons [1/(cm³s)]");
	am3.def("set_injection_rate_mu_plus_left", SET_ARGS_VEC(AM3, set_injection_rate_mu_plus_left, double), "Set external injection rates of left-handed positive muons [1/(cm³s)]");
	am3.def("set_injection_rate_mu_minus_right", SET_ARGS_VEC(AM3, set_injection_rate_mu_minus_right, double), "Set external injection rates of right-handed negative muons [1/(cm³s)]");
	am3.def("set_injection_rate_mu_plus_right", SET_ARGS_VEC(AM3, set_injection_rate_mu_plus_right, double), "Set external injection rates of right-handed positive muons [1/(cm³s)]");
	am3.def("set_injection_rate_electron_neutrinos", SET_ARGS_VEC(AM3, set_injection_rate_electron_neutrinos, double), "Set external injection rates of electron neutrinos [1/(cm³s)]");
	am3.def("set_injection_rate_electron_anti_neutrinos", SET_ARGS_VEC(AM3, set_injection_rate_electron_anti_neutrinos, double), "Set external injection rates of anti-electron neutrinos [1/(cm³s)]");
	am3.def("set_injection_rate_muon_neutrinos", SET_ARGS_VEC(AM3, set_injection_rate_muon_neutrinos, double), "Set external injection rates of muon neutrinos [1/(cm³s)]");
	am3.def("set_injection_rate_muon_anti_neutrinos", SET_ARGS_VEC(AM3, set_injection_rate_muon_anti_neutrinos, double), "Set external injection rates of antu-muon neutrinos [1/(cm³s)]");
	am3.def("set_injection_rate_positrons", SET_ARGS_VEC(AM3, set_injection_rate_positrons, double), "Set external injection rates of positrons [1/(cm³s)]");


	// Escape array terms 
	am3.def("set_t_proton_escape", SET_ARGS_VEC(AM3, set_t_proton_escape, double), "Set escape timescale of protons as an array. [s]");
	am3.def("set_t_neutron_escape", SET_ARGS_VEC(AM3, set_t_neutron_escape, double), "Set escape timescale of neutrons as an array. [s]");
	am3.def("set_t_pion_escape", SET_ARGS_VEC(AM3, set_t_pion_escape, double), "Set escape timescale of pions as an array. [s]");
	am3.def("set_t_muon_escape", SET_ARGS_VEC(AM3, set_t_muon_escape, double), "Set escape timescale of muons as an array. [s]");
	am3.def("set_t_neutrino_escape", SET_ARGS_VEC(AM3, set_t_neutrino_escape, double), "Set escape timescale of neutrinos as an array. [s]");
	am3.def("set_t_pair_escape", SET_ARGS_VEC(AM3, set_t_pair_escape, double), "Set escape timescale of electrons/positrons as an array. [s]");
	am3.def("set_t_photon_escape", SET_ARGS_VEC(AM3, set_t_photon_escape, double), "Set escape timescale of photons as an array. [s]");


	// Extra cooling array terms 
	am3.def("set_t_proton_extra_cooling", SET_ARGS_VEC(AM3, set_t_proton_extra_cooling, double), "Set extra cooling timescale of protons as an array. [s]");
	am3.def("set_t_neutron_extra_cooling", SET_ARGS_VEC(AM3, set_t_neutron_extra_cooling, double), "Set extra cooling timescale of neutrons as an array. [s]");
	am3.def("set_t_pion_extra_cooling", SET_ARGS_VEC(AM3, set_t_pion_extra_cooling, double), "Set extra cooling timescale of pions as an array. [s]");
	am3.def("set_t_muon_extra_cooling", SET_ARGS_VEC(AM3, set_t_muon_extra_cooling, double), "Set extra cooling timescale of muons as an array. [s]");
	am3.def("set_t_neutrino_extra_cooling", SET_ARGS_VEC(AM3, set_t_neutrino_extra_cooling, double), "Set extra cooling timescale of neutrinos as an array. [s]");
	am3.def("set_t_pair_extra_cooling", SET_ARGS_VEC(AM3, set_t_pair_extra_cooling, double), "Set extra cooling timescale of electrons/positrons as an array. [s]");
	am3.def("set_t_photon_extra_cooling", SET_ARGS_VEC(AM3, set_t_photon_extra_cooling, double), "Set extra cooling timescale of photons as an array. [s]");


	// #########################################################################
	// functions to read out the timescales


	// Interaction timescales
	// Note that the timescales are only computed when the respective process is switched on

	am3.def("get_t_proton_syn", GET_ARGS_VEC(AM3, get_t_proton_syn, double), "Get timescale array of proton synchrotron cooling [s]");
	am3.def("get_t_proton_compton", GET_ARGS_VEC(AM3, get_t_proton_compton, double), "Get timescale array of proton inverse Compton cooling [s]");
	am3.def("get_t_proton_acceleration", GET_ARGS_VEC(AM3, get_t_proton_acceleration, double), "Get timescale array of proton acceleration [s]");
	am3.def("get_t_proton_adiabatic", GET_ARGS_VEC(AM3, get_t_proton_adiabatic, double), "Get timescale array of proton adiabatic cooling [s]");
	am3.def("get_t_proton_escape", GET_ARGS_VEC(AM3, get_t_proton_escape, double), "Get timescale array of proton escape [s]");
	am3.def("get_t_proton_bethe_heitler", GET_ARGS_VEC(AM3, get_t_proton_bethe_heitler, double), "Get timescale array of proton Bethe-Heitler cooling [s]");
	am3.def("get_t_proton_photopion", GET_ARGS_VEC(AM3, get_t_proton_photopion, double), "Get timescale array of proton photopion cooling [s]");
	am3.def("get_t_proton_proton_proton", GET_ARGS_VEC(AM3, get_t_proton_proton_proton, double), "Get timescale array of proton-proton cooling [s]");
	am3.def("get_t_proton_extra_cooling", GET_ARGS_VEC(AM3, get_t_proton_extra_cooling, double), "Get timescale array of proton extra cooling term [s]");
	
	am3.def("get_t_neutron_escape", GET_ARGS_VEC(AM3, get_t_neutron_escape, double), "Get timescale array of neutron escape [s]");
	am3.def("get_t_neutron_extra_cooling", GET_ARGS_VEC(AM3, get_t_neutron_extra_cooling, double), "Get timescale array of neutron extra cooling term [s]");
	
	am3.def("get_t_pion_syn", GET_ARGS_VEC(AM3, get_t_pion_syn, double), "Get timescale array of Charged pion synchrotron cooling [s]");
	am3.def("get_t_pion_compton", GET_ARGS_VEC(AM3, get_t_pion_compton, double), "Get timescale array of Charged pion inverse Compton [s]");
	am3.def("get_t_pion_escape", GET_ARGS_VEC(AM3, get_t_pion_escape, double), "Get timescale array of Charged pion escape [s]");
	am3.def("get_t_pion_decay", GET_ARGS_VEC(AM3, get_t_pion_decay, double), "Get timescale array of Charged pion decay [s]");
	am3.def("get_t_pion_extra_cooling", GET_ARGS_VEC(AM3, get_t_pion_extra_cooling, double), "Get timescale array of Charged pion extra cooling term [s]");

	am3.def("get_t_muon_syn", GET_ARGS_VEC(AM3, get_t_muon_syn, double), "Get timescale array of muon synchrotron cooling [s]");
	am3.def("get_t_muon_compton", GET_ARGS_VEC(AM3, get_t_muon_compton, double), "Get timescale array of muon inverse Compton [s]");
	am3.def("get_t_muon_escape", GET_ARGS_VEC(AM3, get_t_muon_escape, double), "Get timescale array of muon escape [s]");
	am3.def("get_t_muon_decay", GET_ARGS_VEC(AM3, get_t_muon_decay, double), "Get timescale array of muon decay [s]");
	am3.def("get_t_muon_extra_cooling", GET_ARGS_VEC(AM3, get_t_muon_extra_cooling, double), "Get timescale array of muon extra cooling term [s]");

	am3.def("get_t_neutrino_escape", GET_ARGS_VEC(AM3, get_t_neutrino_escape, double), "Get timescale array of neutrino escape [s]");
	am3.def("get_t_neutrino_extra_cooling", GET_ARGS_VEC(AM3, get_t_neutrino_extra_cooling, double), "Get timescale array of neutrino extra cooling term [s]");
	
	am3.def("get_t_pair_syn", GET_ARGS_VEC(AM3, get_t_pair_syn, double), "Get timescale array of pair synchrotron cooling [s]");
	am3.def("get_t_pair_compton", GET_ARGS_VEC(AM3, get_t_pair_compton, double), "Get timescale array of pair inverse Compton cooling [s]");
	am3.def("get_t_pair_acceleration", GET_ARGS_VEC(AM3, get_t_pair_acceleration, double), "Get timescale array of pair acceleration [s]");
	am3.def("get_t_pair_adiabatic", GET_ARGS_VEC(AM3, get_t_pair_adiabatic, double), "Get timescale array of pair adiabatic cooling [s]");
	am3.def("get_t_pair_escape", GET_ARGS_VEC(AM3, get_t_pair_escape, double), "Get timescale array of pair escape [s]");
	am3.def("get_t_pair_extra_cooling", GET_ARGS_VEC(AM3, get_t_pair_extra_cooling, double), "Get timescale array of pair extra cooling term [s]");
	am3.def("get_t_pair_emission_from_annihilation", GET_ARGS_VEC(AM3, get_t_pair_emission_from_annihilation, double), "Get timescale array of pair injection from photon annihilation [s]");
	am3.def("get_t_pair_emission_from_injection", GET_ARGS_VEC(AM3, get_t_pair_emission_from_injection, double), "Get timescale array of pair injection from primary injection [s]");
	am3.def("get_t_pair_emission_from_bethe_heitler", GET_ARGS_VEC(AM3, get_t_pair_emission_from_bethe_heitler, double), "Get timescale array of pair injection from Bethe-Heitler [s]");
	am3.def("get_t_pair_emission_from_photopion", GET_ARGS_VEC(AM3, get_t_pair_emission_from_photopion, double), "Get timescale array of pair injection from photopion muon decay [s]");
	am3.def("get_t_pair_emission_from_proton_proton", GET_ARGS_VEC(AM3, get_t_pair_emission_from_proton_proton, double), "Get timescale array of pair injection from proton-proton muon decay [s]");

	am3.def("get_t_photon_ssa", GET_ARGS_VEC(AM3, get_t_photon_ssa, double), "Get timescale array of photon attenuation from synchrotron self-absorption by electrons and positrons [s]");
	am3.def("get_t_photon_compton", GET_ARGS_VEC(AM3, get_t_photon_compton, double), "Get timescale array of photon inverse-Compton upscattering [s]");
	am3.def("get_t_photon_escape", GET_ARGS_VEC(AM3, get_t_photon_escape, double), "Get timescale array of photon escape [s]");
	am3.def("get_t_photon_extra_cooling", GET_ARGS_VEC(AM3, get_t_photon_extra_cooling, double), "Get timescale array of photon extra cooling term [s]");
	am3.def("get_t_photon_annihilation", GET_ARGS_VEC(AM3, get_t_photon_annihilation, double), "Get timescale array of photon annihilation [s]");
	am3.def("get_t_photon_photopion", GET_ARGS_VEC(AM3, get_t_photon_photopion, double), "Get timescale array of photon losses from photopion production [s].");
	am3.def("get_t_photon_emission_from_syn", GET_ARGS_VEC(AM3, get_t_photon_emission_from_syn, double), "Get timescale array of photon injection from all synchrotron emission [s]");
	am3.def("get_t_photon_emission_from_ic", GET_ARGS_VEC(AM3, get_t_photon_emission_from_ic, double), "Get timescale array of photon injection from all inverse Compton emission [s]");
	am3.def("get_t_photon_emission_from_pi0", GET_ARGS_VEC(AM3, get_t_photon_emission_from_pi0, double), "Get timescale array of photon injection from neutral pion decay [s]");



	am3.def("estimate_max_electron_energy", &AM3::estimate_max_electron_energy, "Set maximum electron energy self-consistently by balancing losses and acceleration");
	am3.def("estimate_max_proton_energy", &AM3::estimate_max_proton_energy, "Set maximum proton energy self-consistently by balancing losses and acceleration");

	am3.def("get_estimated_electron_emax", &AM3::get_estimated_electron_emax, "Get maximum electron energy self-consistently by balancing losses and acceleration [eV]");
	am3.def("get_estimated_proton_emax", &AM3::get_estimated_proton_emax, "Get maximum proton energy self-consistently by balancing losses and acceleration [eV]");




	// #########################################################################
	// functions to profile the speed of the AM3 calculation

	am3.def("get_profile_timing", &AM3::get_profile_timing, "Returns value of switch if run-times are measured (1=yes, 0=no)");
	am3.def("set_profile_timing", &AM3::set_profile_timing, "Sets value of switch if run-times are measured (1=yes, 0=no)");
	am3.def("get_profiled_times", &AM3::get_profiled_times, "Returns an array with the run-times of 36 sub-steps profiled in the evolution of one step");
	am3.def("get_profiled_time_labels", &AM3::get_profiled_time_labels, "Returns an array with the labels of 36 sub-steps profiled in the evolution of one step");

	// #########################################################################
	// Deprecated functions

	am3.def("get_escape_fraction_pairs", &AM3::get_escape_fraction_pairs, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of electrons and positrons. The positron escape timescale will then be escape_timescale / escape_fraction_pairs.");
	am3.def("get_escape_fraction_photons", &AM3::get_escape_fraction_photons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of photons. The photon escape timescale will then be escape_timescale / escape_fraction_photons.");
	am3.def("get_escape_fraction_protons", &AM3::get_escape_fraction_protons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of protons. The proton escape timescale will then be escape_timescale / escape_fraction_protons.");
	am3.def("get_escape_fraction_neutrons", &AM3::get_escape_fraction_neutrons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of neutrons. The neutron escape timescale will then be escape_timescale / escape_fraction_neutrons.");
	am3.def("get_escape_fraction_pions", &AM3::get_escape_fraction_pions, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of charged pions. The pion escape timescale will then be escape_timescale / escape_fraction_pions.");
	am3.def("get_escape_fraction_muons", &AM3::get_escape_fraction_muons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of muons. The muon escape timescale will then be escape_timescale / escape_fraction_muons.");
	am3.def("get_escape_fraction_neutrinos", &AM3::get_escape_fraction_neutrinos, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nGet current escape fraction of neutrinos. The neutrino escape timescale will then be escape_timescale / escape_fraction_neutrinos.");

	am3.def("set_escape_fraction_charged_particles", &AM3::set_escape_fraction_charged_particles, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fractions of all charged particles to the same input value.\nThis action overwrites the escape fractions set before for individual species.");
	am3.def("set_escape_fraction_neutral_particles", &AM3::set_escape_fraction_neutral_particles, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fractions of all neutral particles to the same input value.\nThis action overwrites the escape fractions set before for individual species.");
	am3.def("set_escape_fraction_pairs", &AM3::set_escape_fraction_pairs, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of electrons and positrons. The final positron escape tiemscale will be escape_timescale / escape_fraction_pairs.\nDefault: 1.0 (free streaming).\nSet to a value <1 for partial electron confinement.");
	am3.def("set_escape_fraction_photons", &AM3::set_escape_fraction_photons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of photons. The final photon escape tiemscale will be escape_timescale / escape_fraction_photons.\nSet to 1.0 for free streaming of photons or <1 for partial photon confinement.\nDefault: 1.0");
	am3.def("set_escape_fraction_protons", &AM3::set_escape_fraction_protons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of protons. The final proton escape tiemscale will be escape_timescale / escape_fraction_protons.\nSet to 1.0 for free streaming of protons or <1 for partial proton confinement.\nDefault: 1.0");
	am3.def("set_escape_fraction_neutrons", &AM3::set_escape_fraction_neutrons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of neutrons. The final neutron escape tiemscale will be escape_timescale / escape_fraction_neutrons.\nSet to 1.0 for free streaming of neutrons or <1 for partial neutron confinement.\nDefault: 1.0");
	am3.def("set_escape_fraction_pions", &AM3::set_escape_fraction_pions, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of charged pions. The final pion escape tiemscale will be escape_timescale / escape_fraction_pions.\nSet to 1.0 for free streaming of pions or <1 for partial pion confinement.\nDefault: 1.0");
	am3.def("set_escape_fraction_muons", &AM3::set_escape_fraction_muons, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of muons. The final muon escape tiemscale will be escape_timescale / escape_fraction_muons.\nSet to 1.0 for free streaming of muons or <1 for partial muon confinement.\nDefault: 1.0");
	am3.def("set_escape_fraction_neutrinos", &AM3::set_escape_fraction_neutrinos, "[Deprecation warning: Since version 1.2, it is recommended to work directly with escape rates rather than escape fractions.]\nSet escape fraction of neutrinos. The final neutrino escape tiemscale will be escape_timescale / escape_fraction_neutrinos.\nSet to 1.0 for free streaming of neutrinos or <1 for partial neutrino confinement.\nDefault: 1.0");

	// // am3.def("evolve_step", (void(SimulationManager::*)()) & SimulationManager::evolve_step, "Evolve System one timestep"); // evolve one timestep

	// // switches
	// // General
	// // Optimizers
	// am3.def("optimize_compton", &AM3::optimize_compton, "Include fast e inverse Compton emission.\nSet to 0 (off) / 1 (on)");
	// am3.def("optimize_annihilation_pair_emission", &AM3::optimize_annihilation_pair_emission, "Switch to use 14-bin approx. for kernel of injection of lepton pairs due to gamma gamma pair annihilation.\nSet to 0 (off) / 1 (on)");
	// am3.def("optimize_photopion", &AM3::optimize_photopion, "Include fast version of photopion pion-production.\nSet to 0 (off) / 1 (on)");
	// am3.def("optimize_bethe_heitler", &AM3::optimize_bethe_heitler, "Include fast version of Bethe-Heitler e-production.\nSet to 0 (off) / 1 (on)");

	// // Verbosity
	// am3.def("profile_timing", &AM3::profile_timing, "Print out run time of different tasks within the simulation: 0=off, 1=on");
	// am3.def("get_timing", GET_ARGS(SimulationManager, get_timing, double, 36), "Get array with computing time taken by each function in the solver evolution");


	// Input/Output
	// #########################################################################
	

	
	
	// am3.def(
	// 	"get_egrid_lep",
	// 	[](AM3 &a ){
	// 		return py::array_t<double>(
	// 			py::buffer_info(
	// 				a.get_egrid_lep(),
	// 				sizeof(double),
	// 				py::format_descriptor<double>::format(),
	// 				1,
	// 				{(size_t) a.get_NBINS_TEST()},
	// 				{sizeof(double)}
	// 			)
	// 		);
	// 	},
	// 	py::return_value_policy::copy,
	// 	"Get array with electron and positron energy grid [eV]."
	// );
	// am3.def("get_NBINS_TEST", &AM3::get_NBINS_TEST);
	// am3.def("set_NBINS_TEST", &AM3::set_NBINS_TEST);
	// am3.def(
	// 	"get_test_array",
	// 	[](AM3 &a)
	// 	{
	// 		// std arr = a.get_test_array();
	// 		return py::array_t<double>(a.get_test_array().size(), a.get_test_array().data());
	// 	},
	// 	py::return_value_policy::copy,
	// 	"Get test array");
	// am3arrays.def(
	// 	"protons",
	// 	[](AM3Arrays &a)
	// 	{
	// 		// std arr = a.get_test_array();
	// 		return py::array_t<double>(a.protons.size(), a.protons.data());
	// 	},
	// 	py::return_value_policy::copy,
	// 	"Get test array");



}	
