/**
 * @file AM3.h
 * @date 2023-06-17
 * 
 * Format input and output functions are calculated in this class
 * 
 */

#ifndef AM3_H
#define AM3_H

#include "global_defs.h"
#include "SimulationManager.h"
#include "RunParams.h"
#include "AM3Arrays.h"
#include <vector>
#include <tuple>


/**
 * @class AM3
 * @brief Main class for interaction with user.
 *
 * This class contains the interface for the user to AM3. It includes:
 * - general functions
 * - functions to turn on and off different processes
 * - functions to get/set physical parameters
 * - functions related to the energy grids
 * - functions to get/set the current particles densities
 * - functions to get/set the current injection rates
 * - functions to read out the time scales
 * - functions to profile the speed of the AM3 calculation
 * 
 */
class AM3
{
  private:
    RunParams rp;
    AM3Arrays dat;
    SimulationManager sim;

    const double mec2_erg; //! convert electron rest mass to erg
    const double erg2eV;   //! convert erg to eV

  public:
    /**
     * @brief Constructor for the AM3 user interface class.
     */
    AM3();

    // #########################################################################
    // general functions
    // #########################################################################

    /**
     * @brief Pre-calculate the kernels for the interactions.
     */
    void init_kernels(bool verbose);

    /**
     * @brief Reset the current densities of all particles to 0.
     */
    void clear_particle_densities();

    /**
     * @brief Reset the current densities and injection rates 
     * of all particles to 0.
     */
    void clear_am3();

    /**
     * @brief Evolve AM3 for one time step.
     */
    void evolve_step();

    /**
     * @brief Get the vrbosity level (how much output the code generates).
     */
    double get_verbosity_level();
    /**
     * @brief Set the vrbosity level (how much output the code generates).
     * 
     * Possible values are 0 (almost no output) and 1 (a lot of output).
     */
    void set_verbosity_level(bool);

    void init_shared_kernels(AM3 &existing_am3, bool verbose);

    void estimate_memory_usage();

    // #########################################################################
    // functions to turn on and off different processes
    // #########################################################################
    /**
     * @brief Prints a summary of the switches of all processes.
     */
    void print_process_switches();
    void set_lep_optimizer_on();
    void set_had_optimizer_on();

    // ---------- getters ------------------------------------------------------
    bool get_estimate_max_energies(); // for protons and electrons

    bool get_process_parse_sed();                   // track secondaires and components?
    bool get_process_hadronic();                    // perform any hadronic calculation?
    bool get_process_merge_positrons_into_electrons(); // merge positrons into electrons?
    bool get_process_escape();                // escape
        // expansion related
    bool get_process_adiabatic_cooling(); // adiabatic cooling
    bool get_process_expansion(); // density correction from expansion

        // synchrotron related
    bool get_process_electron_syn();      // electrons/positrons overall switch
    bool get_process_electron_syn_emission();   // e emission
    bool get_process_electron_syn_cooling();  // e cooling
    bool get_process_quantum_syn();     // e: 1=include quantum syn effect; 0=using classical formula only
    bool get_process_quantum_syn_cooling(); // 1=include quantum corrections to syn cooling; 0=classical syn cooling of particles (all particles)
    bool get_process_ssa();      // synchrotron self-absorption with electrons
    bool get_process_proton_syn();      // protons overall switch
    bool get_process_proton_syn_emission();   // p emission
    bool get_process_proton_syn_cooling();  // p cooling
    bool get_process_pion_syn();     // pions overall switch
    bool get_process_pion_syn_emission();  // pions emission
    bool get_process_pion_syn_cooling(); // pions cooling
    bool get_process_muon_syn();     // muons overall switch
    bool get_process_muon_syn_emission();  // mu emission
    bool get_process_muon_syn_cooling(); // mu cooling

        // inverse Compton related
    bool get_process_electron_compton();            // electrons/positrons overall switch
    bool get_process_electron_compton_emission();         // e emission
    bool get_process_electron_compton_cooling();        // e cooling
    bool get_process_compton_photon_energy_loss(); // photon loss term due to upscattering
    bool get_process_proton_compton();            // protons overall switch
    bool get_process_proton_compton_emission();         // p emission
    bool get_process_proton_compton_cooling();        // p cooling
    bool get_process_pion_compton();           // pions overall switch
    bool get_process_pion_compton_emission();        // pions emission
    bool get_process_pion_compton_cooling();       // pions cooling
    bool get_process_muon_compton();           // muons overall switch
    bool get_process_muon_compton_emission();        // mu emission
    bool get_process_muon_compton_cooling();       // mu cooling

        // secondary decay
    bool get_process_pion_decay();  // charged pion decay
    bool get_process_muon_decay();  // muons decay

    // pair production (gamma+gamma -> e- + e+)
    bool get_process_annihilation();               // overall switch for pair production
    bool get_process_annihilation_cooling();    // photon loss term from gamma+gamma -> e- + e+
    bool get_process_annihilation_pair_emission();      // e+/- source term from gamma+gamma -> e- + e+


        // Bethe-Heitler
    bool get_process_bethe_heitler();         // overall switch for Bethe-Heitler
    bool get_process_bethe_heitler_emission();      // electron pair creation source term
    bool get_process_bethe_heitler_cooling();     // proton cooling term

        // p-gamma
    bool get_process_photopion();            // overall switch for p-gamma and cascading
    bool get_process_photopion_emission();         // pion creation source term
    bool get_process_photopion_cooling();        // proton cooling (loss) term
    bool get_process_photopion_photon_loss(); // photon loss term

        // proton proton
    bool get_process_pp();
    bool get_process_pp_emission();
    bool get_process_pp_emission_pi0_into_cascade();
    bool get_process_pp_cooling();

    // optimisations and parameters

    double get_optimize_compton_emission_emin(); // minimum energy to be calculated for outgoing IC photon spectrum
    double get_optimize_compton_target_emax();  // maximum energy of incoming photons to be included
    bool get_optimize_compton_emission_grid();   // (1 or 2) use only nth kernel grid point for integration and interpolate
    bool get_optimize_compton_target_grid();    // (1 or 2) use only nth incoming photon grid point

    bool get_optimize_annihilation_pair_emission(); // 8 bin approximation to kernel
    double get_annihilation_pair_emission_max_com_energy(); // factor above threshold used as upper limit of integration for full kernel

    bool get_optimize_bethe_heitler_outgoing_pairs_grid(); // (1 or 2) use only nth kernel grid point for integration and interpolate
    double get_optimize_bethe_heitler_incoming_protons_min();
    double get_optimize_bethe_heitler_target_photon_max(); // maximum energy of incoming photons to be included

    bool get_optimize_photopion_target_photon_grid();   // (1 or 2) use only nth kernel grid point for integration
    double get_optimize_photopion_target_photon_max(); // maximum energy of incoming photons to be included

    int get_pp_model_charged_pions(); // Kelner et al. 2006: 0=SYBILL, 1=QGSJET
    int get_pp_model_neutral_pions(); // Kafexhiu et al. 2014: 0=SYBILL, 1=QGSJET, 2=Geant4, 3=Pythia8
    double get_pp_transition_energy_to_delta_approx(); // transistion energy for pp, below which delta approx. is used

    // solver
    bool get_solver_simpleqintegration();
    double get_solver_threshold_cool_dom();
    double get_solver_threshold_esc_dom();
    double get_solver_threshold_matrix();


    // ---------- setters ------------------------------------------------------
    void set_estimate_max_energies(bool new_value); // for protons and electrons

    void set_process_parse_sed(bool new_value);                   // track secondaires and components?
    void set_process_hadronic(bool new_value);                    // perform any hadronic calculation?
    void set_process_merge_positrons_into_electrons(bool new_value); // merge positrons into electrons?
    void set_process_escape(bool new_value);                // escape
        // expansion related
    void set_process_adiabatic_cooling(bool new_value); // adiabatic cooling
    void set_process_expansion(bool new_value); // density correction from expansion

        // synchrotron related
    void set_process_electron_syn(bool new_value);      // electrons/positrons overall switch
    void set_process_electron_syn_emission(bool new_value);   // e emission
    void set_process_electron_syn_cooling(bool new_value);  // e cooling
    void set_process_quantum_syn(bool new_value);     // e: 1=include quantum syn effect; 0=using classical formula only
    void set_process_quantum_syn_cooling(bool new_value); // 1=include quantum corrections to syn cooling; 0=classical syn cooling of particles (all particles)
    void set_process_ssa(bool new_value);      // synchrotron self-absorption with electrons
    void set_process_proton_syn(bool new_value);      // protons overall switch
    void set_process_proton_syn_emission(bool new_value);   // p emission
    void set_process_proton_syn_cooling(bool new_value);  // p cooling
    void set_process_muon_syn(bool new_value);     // muons overall switch
    void set_process_muon_syn_emission(bool new_value);  // mu emission
    void set_process_muon_syn_cooling(bool new_value); // mu cooling
    void set_process_pion_syn(bool new_value);     // pions overall switch
    void set_process_pion_syn_emission(bool new_value);  // pions emission
    void set_process_pion_syn_cooling(bool new_value); // pions cooling

        // inverse Compton related
    void set_process_electron_compton(bool new_value);            // electrons/positrons overall switch
    void set_process_electron_compton_emission(bool new_value);         // e emission
    void set_process_electron_compton_cooling(bool new_value);        // e cooling
    void set_process_compton_photon_energy_loss(bool new_value); // photon loss term due to upscattering
    void set_process_proton_compton(bool new_value);            // protons overall switch
    void set_process_proton_compton_emission(bool new_value);         // p emission
    void set_process_proton_compton_cooling(bool new_value);        // p cooling
    void set_process_pion_compton(bool new_value);           // pions overall switch
    void set_process_pion_compton_emission(bool new_value);        // pions emission
    void set_process_pion_compton_cooling(bool new_value);       // pions cooling
    void set_process_muon_compton(bool new_value);           // muons overall switch
    void set_process_muon_compton_emission(bool new_value);        // mu emission
    void set_process_muon_compton_cooling(bool new_value);       // mu cooling

        // secondary decay
    void set_process_pion_decay(bool new_value);  // charged pion decay
    void set_process_muon_decay(bool new_value);  // muons decay

        // pair production (gamma+gamma -> e- + e+)
    void set_process_annihilation(bool new_value);               // overall switch for pair production
    void set_process_annihilation_cooling(bool new_value);    // photon loss term from gamma+gamma -> e- + e+
    void set_process_annihilation_pair_emission(bool new_value);      // e+/- source term from gamma+gamma -> e- + e+

        // Bethe-Heitler
    void set_process_bethe_heitler(bool new_value);         // overall switch for Bethe-Heitler
    void set_process_bethe_heitler_emission(bool new_value);      // electron pair creation source term
    void set_process_bethe_heitler_cooling(bool new_value);     // proton cooling term

        // p-gamma
    void set_process_photopion(bool new_value);            // overall switch for p-gamma and cascading
    void set_process_photopion_emission(bool new_value);         // pion creation source term
    void set_process_photopion_cooling(bool new_value);        // proton cooling (loss) term
    void set_process_photopion_photon_loss(bool new_value); // photon loss term

        // proton proton
    void set_process_pp(bool new_value);
    void set_process_pp_emission(bool new_value);
    void set_process_pp_emission_pi0_into_cascade(bool new_value);
    void set_process_pp_cooling(bool new_value);

    // optimisations + parameters

    void set_optimize_compton_emission_emin(double new_value); // minimum energy to be calculated for outgoing IC photon spectrum
    void set_optimize_compton_target_emax(double new_value);  // maximum energy of incoming photons to be included
    void set_optimize_compton_emission_grid(bool new_value);   // (1 or 2) use only nth kernel grid point for integration and interpolate
    void set_optimize_compton_target_grid(bool new_value);    // (1 or 2) use only nth incoming photon grid point

    void set_optimize_annihilation_pair_emission(bool new_value); // 8 bin approximation to kernel
    void set_annihilation_pair_emission_max_com_energy(double new_value); // factor above threshold used as upper limit of integration for full kernel

    void set_optimize_bethe_heitler_outgoing_pairs_grid(bool new_value); // (1 or 2) use only nth kernel grid point for integration and interpolate
    void set_optimize_bethe_heitler_incoming_protons_min(double new_value);
    void set_optimize_bethe_heitler_target_photon_max(double new_value); // maximum energy of incoming photons to be included

    void set_optimize_photopion_target_photon_grid(bool new_value);   // (1 or 2) use only nth kernel grid point for integration
    void set_optimize_photopion_target_photon_max(double new_value); // maximum energy of incoming photons to be included

    void set_pp_model_charged_pions(int new_value); // Kelner et al. 2006: 0=SYBILL, 1=QGSJET
    void set_pp_model_neutral_pions(int new_value); // Kafexhiu et al. 2014: 0=SYBILL, 1=QGSJET, 2=Geant4, 3=Pythia8
    void set_pp_transition_energy_to_delta_approx(double new_value); // transistion energy for pp, below which delta approx. is used [eV]

    void set_solver_simpleqintegration(bool new_value);
    void set_solver_threshold_cool_dom(double new_value);
    void set_solver_threshold_esc_dom(double new_value);
    void set_solver_threshold_matrix(double new_value);




    // #########################################################################
    // functions to get/set physical parameters
    // #########################################################################

    // Getters
    double get_mag_field();
    double get_solver_time_step();
    double get_escape_timescale();
    double get_expansion_timescale();
    double get_pp_target_proton_density();
    double get_escape_fraction_pairs();
    double get_escape_fraction_photons();
    double get_escape_fraction_protons();
    double get_escape_fraction_neutrons();
    double get_escape_fraction_pions();
    double get_escape_fraction_muons();
    double get_escape_fraction_neutrinos();
    std::tuple<
      double, double, double, double, double, double, double, double
    > get_powerlaw_injection_parameters_electrons();
    std::tuple<
      double, double, double, double, double, double, double, double
    > get_powerlaw_injection_parameters_protons();
    double get_electron_accel_factor();
    double get_proton_accel_factor();

    // Setters
    void set_mag_field(double);
    void set_solver_time_step(double); //! Set time step of the numerical solver [s]. 
                                       //! For very optically thick environments where max rate >> 100 * escape rate,
                                       //! it is advised to test lower values to make sure there are no hardness-related 
                                       //! imprecisions in the result. Default: 0.01 * escape_timescale
    void set_escape_timescale(double);
    void set_expansion_timescale(double);
    void set_pp_target_proton_density(double);

    void set_escape_fraction_charged_particles(double); //! Set escape fraction for all charged species (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_neutral_particles(double); //! Set escape fraction for all neutral species (<=1, default 1.0 == free streaming regime)
    
    void set_escape_fraction_pairs(double); //! Set escape fraction specifically for electrons and positrons (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_photons(double); //! Set escape fraction specifically for photons (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_protons(double); //! Set escape fraction specifically for protons (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_neutrons(double); //! Set escape fraction specifically for neutrons (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_pions(double); //! Set escape fraction specifically for pions (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_muons(double); //! Set escape fraction specifically for muons (<=1, default 1.0 == free streaming regime)
    void set_escape_fraction_neutrinos(double); //! Set escape fraction specifically for neutrinos (<=1, default 1.0 == free streaming regime)
    void set_powerlaw_injection_parameters_electrons(
      double volume, double lum, double emin, double ebreak,
      double emax, double index_low, double index_high,
      double cutoff_steepness); //! Set electron power-law parameters for template injection. 
                                //! By default the luminosity is set to 0.0 so no particles are injected
    void set_powerlaw_injection_parameters_protons(
      double volume, double lum, double emin, double ebreak,
      double emax, double index_low, double index_high,
      double cutoff_steepness); //! Set proton power-law parameters for template injection. 
                                //! By default the luminosity is set to 0.0 so no particles are injected
    void set_electron_accel_factor(double);
    void set_proton_accel_factor(double);

    // #########################################################################
    // functions related to the energy grids
    // #########################################################################
    
    vector<double> get_egrid_lep(); //!< Return the electron/positron energy grid in eV
    vector<double> get_egrid_photons(); //!< Return the photon energy grid in eV
    vector<double> get_egrid_had(); //!< Return the proton/neutron energy grid in eV
    vector<double> get_egrid_neutrinos(); //!< Return the neutrino energy grid in eV

    int get_grid_size_lep();
    int get_grid_size_photons();
    int get_grid_size_had();
    int get_grid_size_neutrinos();

    int eV_to_lep_grid_index(double E_eV);
    int eV_to_photon_grid_index(double E_eV);
    int eV_to_had_grid_index(double E_eV);
    int eV_to_neutrino_grid_index(double E_eV);
    
    double get_log_energy_spacing(); 

    
    void update_energy_grid(
      double Egamma_min_eV, double Enu_min_eV, double E_max_eV);

    // #########################################################################
    // functions to get/set the current particles densities
    // #########################################################################

    // ======== particle arrays =========

    // Spectrum form dndlnE [1/cm³]
    // electron/positron energy of grid [i] : E = exp(i*D_X) m_e c^2
    // photon energy of grid [i] : E = exp( (XI+i)*D_X ) m_e c^2
    // all other particles energy of grid [i] : E = exp(i*D_X) GeV

    // ---------- getters ------------------------------------------------------

    // protons
    vector<double> get_protons(); //! Return proton spectrum, Edn/dE, in cm^-3
    // neutrons
    vector<double> get_neutrons(); //! Return neutron spectrum, Edn/dE, in cm^-3
    // pions
    vector<double> get_pions(); //! Return charged pion spectrum, Edn/dE, in cm^-3
    vector<double> get_pion_plus(); //! Return pion plus spectrum, Edn/dE, in cm^-3
    vector<double> get_pion_minus(); //! Return pion minus spectrum, Edn/dE, in cm^-3
    
    // components
    vector<double> get_pion_plus_photopion(); //! return pion plus spectrum from p-gamma in cm^-3
    vector<double> get_pion_minus_photopion(); //! return pion minus spectrum from p-gamma in cm^-3
    vector<double> get_pions_photopion(); //! return charged pion spectrum from p-gamma in cm^-3
    vector<double> get_pion_plus_proton_proton(); //! return pion plus spectrum from p-p in cm^-3
    vector<double> get_pion_minus_proton_proton(); //! return pion minus spectrum from p-p in cm^-3
    vector<double> get_pions_proton_proton(); //! return charged pion spectrum from p-p in cm^-3
    
    //! muons
    
    vector<double> get_mu_plus_left(); 
    vector<double> get_mu_plus_right();
    vector<double> get_mu_minus_left();
    vector<double> get_mu_minus_right();
    vector<double> get_muons();
    
    // //! pg = p-gamma muons
    vector<double> get_mu_plus_left_photopion(); 
    vector<double> get_mu_plus_right_photopion();
    vector<double> get_mu_minus_left_photopion();
    vector<double> get_mu_minus_right_photopion();
    vector<double> get_muons_photopion();
    // //! pp = p-p muons
    vector<double> get_mu_plus_left_proton_proton(); 
    vector<double> get_mu_plus_right_proton_proton();
    vector<double> get_mu_minus_left_proton_proton();
    vector<double> get_mu_minus_right_proton_proton();
    vector<double> get_muons_proton_proton();
    
    //! neutrinos
    vector<double> get_electron_neutrinos(); //! Return electron neutrino spectrum, , Edn/dE, in cm^-3
    vector<double> get_electron_anti_neutrinos(); //! Return anti-electron neutrino spectrum, , Edn/dE, in cm^-3
    vector<double> get_muon_neutrinos(); //! Return muon neutrino spectrum, , Edn/dE, in cm^-3
    vector<double> get_muon_anti_neutrinos(); //! Return anti-muon neutrino spectrum, , Edn/dE, in cm^-3
    vector<double> get_neutrinos(); //! Return all-flavor neutrino spectrum, , Edn/dE, in cm^-3
    // // components
    vector<double> get_electron_neutrinos_photopion(); //! electron neutrinos
    vector<double> get_electron_anti_neutrinos_photopion(); //! Anti-electron neutrinos
    vector<double> get_muon_neutrinos_photopion(); //! muon neutrinos
    vector<double> get_muon_anti_neutrinos_photopion(); //! anti-muon neutrinos
    vector<double> get_neutrinos_photopion(); //! all flavor neutrinos
    vector<double> get_electron_neutrinos_proton_proton(); //! electron neutrinos
    vector<double> get_electron_anti_neutrinos_proton_proton(); //! Anti-electron neutrinos
    vector<double> get_muon_neutrinos_proton_proton(); //! muon neutrinos
    vector<double> get_muon_anti_neutrinos_proton_proton(); //! anti-muon neutrinos
    vector<double> get_neutrinos_proton_proton(); //! all flavor neutrinos

    //! electrons/positrons
    vector<double> get_electrons(); 
    vector<double> get_positrons(); 
    vector<double> get_pairs(); //! Sum of electrons and positrons
    //! electron components
    vector<double> get_pairs_injected();
    vector<double> get_pairs_annihilation();
    vector<double> get_pairs_bethe_heitler();
    vector<double> get_pairs_photopion();
    vector<double> get_pairs_proton_proton();

    //! All photons
    vector<double> get_photons(); 
    //! Photons not including externally injected fields
    vector<double> get_photons_except_injected(); 
    //! photon components: sy = synchrotron; ic = inerse Compton
    
    
    //! photon spectra from corresponding interaction channels, Edn/dE, in cm^-3
    vector<double> get_photons_injected_electrons_syn(); //! insy =  syn from input injected electrons/positrons
    vector<double> get_photons_injected_electrons_compton(); //! inic =  ic from input injected electrons/positrons
    vector<double> get_photons_injected_electrons_syn_compton(); //! insyic = syn and ic emission from injected electrons/positrons
    vector<double> get_photons_bethe_heitler_pairs_syn(); //! bhsy = syn from electrons/positrons produced in BH processes
    vector<double> get_photons_bethe_heitler_pairs_compton(); //! bhic = ic from electrons/positrons produced in BH processes
    vector<double> get_photons_bethe_heitler_pairs_syn_compton(); //! bhsyic = syn and ic from electrons/positrons produced in BH processes
    vector<double> get_photons_annihilation_pairs_syn(); //! sy from electrons/positrons produced by charged pions
    vector<double> get_photons_annihilation_pairs_compton(); //! ic from electrons/positrons produced by charged pions
    vector<double> get_photons_annihilation_pairs_syn_compton(); //! sy and ic from electrons/positrons produced by charged pions
    vector<double> get_photons_photo_pion_pairs_syn(); //! sy from electrons/positrons produced by p-gamma processes
    vector<double> get_photons_photo_pion_pairs_compton(); //! ic from electrons/positrons produced by p-gamma processes
    vector<double> get_photons_photo_pion_pairs_syn_compton(); //! sy and ic from electrons/positrons produced by p-gamma processes
    vector<double> get_photons_proton_proton_pairs_syn(); //! sy from electrons/positrons produced by p-p processes
    vector<double> get_photons_proton_proton_pairs_compton(); //! ic from electrons/positrons produced by p-p processes
    vector<double> get_photons_proton_proton_pairs_syn_compton(); //! sy and ic from electrons/positrons produced by p-p processes
    vector<double> get_photons_protons_syn(); //! proton syn
    vector<double> get_photons_protons_compton(); //! proton ic
    vector<double> get_photons_protons_syn_compton(); //! proton syn and ic
    vector<double> get_photons_pions_syn(); //! syn from charged pions
    vector<double> get_photons_pions_compton(); //! ic from charged pions
    vector<double> get_photons_pions_syn_compton();  //! syn and ic from charged pions
    vector<double> get_photons_muons_syn(); //! muon syn
    vector<double> get_photons_muons_compton(); //! muon ic
    vector<double> get_photons_muons_syn_compton(); //! muon syn and ic
    vector<double> get_photons_pi0_decay(); //! photons from p-p and photopion produced neutral pion decays
    vector<double> get_photons_pi0_decay_photopion(); //! photons from photopion produced neutral pion decays
    vector<double> get_photons_pi0_decay_proton_proton(); //! photons from p-p produced neutral pion decays
    

    // ---------- setters ------------------------------------------------------

    //! setters: set the particle density spectrum, Edn/dE, for each species 
    //! (argument: density in 1/cm³, spectral array should be consistent with the corresponding 
    //! energy grid)
    void set_current_densities_protons(std::vector<double>);
    void set_current_densities_neutrons(vector<double>);
    void set_current_densities_pion_plus(vector<double>);
    void set_current_densities_pion_minus(vector<double>);
    void set_current_densities_pi0(vector<double>);
    void set_current_densities_mu_plus_left(vector<double>);
    void set_current_densities_mu_plus_right(vector<double>);
    void set_current_densities_mu_minus_left(vector<double>);
    void set_current_densities_mu_minus_right(vector<double>);
    void set_current_densities_electron_neutrinos(vector<double>);
    void set_current_densities_electron_anti_neutrinos(vector<double>);
    void set_current_densities_muon_neutrinos(vector<double>);
    void set_current_densities_muon_anti_neutrinos(vector<double>);
    void set_current_densities_electrons(vector<double>);
    void set_current_densities_positrons(vector<double>);
    void set_current_densities_pairs(vector<double>);
    void set_current_densities_photons(vector<double>);


    // #########################################################################
    // functions to get/set the current injection rates
    // #########################################################################
    
    
    //! external injection terms - getters: return external injection rates 
    //! (Edn/dE/dt in cm^-3 s^-1) for each species
    vector<double> get_injection_rate_protons();
    vector<double> get_injection_rate_neutrons();
    vector<double> get_injection_rate_pion_plus();
    vector<double> get_injection_rate_pion_minus();
    vector<double> get_injection_rate_pi0();
    vector<double> get_injection_rate_mu_plus_left();
    vector<double> get_injection_rate_mu_plus_right();
    vector<double> get_injection_rate_mu_minus_left();
    vector<double> get_injection_rate_mu_minus_right();
    vector<double> get_injection_rate_electron_neutrinos();
    vector<double> get_injection_rate_electron_anti_neutrinos();
    vector<double> get_injection_rate_muon_neutrinos();
    vector<double> get_injection_rate_muon_anti_neutrinos();
    vector<double> get_injection_rate_electrons();
    vector<double> get_injection_rate_positrons();
    vector<double> get_injection_rate_photons();



    //! external injection terms - setters: external injection rates for each species 
    //! (argument: Edn/dE/dt, in [cm^-3 s^-1], the injection array should be consistent 
    //! with the corresponding energy grid
    void set_injection_rate_protons(vector<double>);
    void set_injection_rate_neutrons(vector<double>);
    void set_injection_rate_pion_plus(vector<double>);
    void set_injection_rate_pion_minus(vector<double>);
    void set_injection_rate_pi0(vector<double>);
    void set_injection_rate_mu_plus_left(vector<double>);
    void set_injection_rate_mu_plus_right(vector<double>);
    void set_injection_rate_mu_minus_left(vector<double>);
    void set_injection_rate_mu_minus_right(vector<double>);
    void set_injection_rate_electron_neutrinos(vector<double>);
    void set_injection_rate_electron_anti_neutrinos(vector<double>);
    void set_injection_rate_muon_neutrinos(vector<double>);
    void set_injection_rate_muon_anti_neutrinos(vector<double>);
    void set_injection_rate_electrons(vector<double>);
    void set_injection_rate_positrons(vector<double>);
    void set_injection_rate_photons(vector<double>);

    // #########################################################################
    // functions to set the current escape rates
    // #########################################################################


    //! escape terms from arrays - setters: escape rates for each species 
    //! (argument: alpha=1/tau, in [s^-1], the escape array should be consistent 
    //! with the corresponding energy grid
    void set_t_proton_escape(vector<double>);
    void set_t_neutron_escape(vector<double>);
    void set_t_pion_escape(vector<double>);
    void set_t_muon_escape(vector<double>);
    void set_t_neutrino_escape(vector<double>);
    void set_t_pair_escape(vector<double>);
    void set_t_photon_escape(vector<double>);

    // #########################################################################
    // functions to set the current extra cooling rates
    // #########################################################################


    //! extra cooling terms from arrays - setters: extra cooling rates for each species 
    //! (argument: A=1/tau, in [s^-1], the extra cooling array should be consistent 
    //! with the corresponding energy grid
    void set_t_proton_extra_cooling(vector<double>);
    void set_t_neutron_extra_cooling(vector<double>);
    void set_t_pion_extra_cooling(vector<double>);
    void set_t_muon_extra_cooling(vector<double>);
    void set_t_neutrino_extra_cooling(vector<double>);
    void set_t_pair_extra_cooling(vector<double>);
    void set_t_photon_extra_cooling(vector<double>);

    // #########################################################################
    // functions to read out the time scales
    // #########################################################################
    
    vector<double> get_t_proton_syn();
    vector<double> get_t_proton_compton();
    vector<double> get_t_proton_acceleration();
    vector<double> get_t_proton_adiabatic();
    vector<double> get_t_proton_escape();
    vector<double> get_t_proton_bethe_heitler();
    vector<double> get_t_proton_photopion();
    vector<double> get_t_proton_proton_proton();
    vector<double> get_t_proton_extra_cooling();

    vector<double> get_t_neutron_escape();
    vector<double> get_t_neutron_extra_cooling();

    vector<double> get_t_pion_syn();
    vector<double> get_t_pion_compton();
    vector<double> get_t_pion_escape();
    vector<double> get_t_pion_decay();
    vector<double> get_t_pion_extra_cooling();

    vector<double> get_t_muon_syn();
    vector<double> get_t_muon_compton();
    vector<double> get_t_muon_escape();
    vector<double> get_t_muon_decay();
    vector<double> get_t_muon_extra_cooling();

    vector<double> get_t_neutrino_escape();
    vector<double> get_t_neutrino_extra_cooling();

    vector<double> get_t_pair_syn();
    vector<double> get_t_pair_compton();
    vector<double> get_t_pair_acceleration();
    vector<double> get_t_pair_adiabatic();
    vector<double> get_t_pair_escape();
    vector<double> get_t_pair_emission_from_annihilation();
    vector<double> get_t_pair_emission_from_injection();
    vector<double> get_t_pair_emission_from_bethe_heitler();
    vector<double> get_t_pair_emission_from_photopion();
    vector<double> get_t_pair_emission_from_proton_proton();
    vector<double> get_t_pair_extra_cooling();
    
    vector<double> get_t_photon_ssa();
    vector<double> get_t_photon_compton();
    vector<double> get_t_photon_escape();
    vector<double> get_t_photon_annihilation();
    vector<double> get_t_photon_photopion();
    vector<double> get_t_photon_emission_from_syn();
    vector<double> get_t_photon_emission_from_ic();
    vector<double> get_t_photon_emission_from_pi0();
    vector<double> get_t_photon_extra_cooling();



    /**
     * @brief Estimates the maximum electron energy.
     * 
     * This function estimates the maximum electron energy by balancing all
     * energy cooling/sink times with the acceleration time using the value
     * electron_accel_factor (default 1).
     */
    void estimate_max_electron_energy();
    /**
     * @brief Estimates the maximum proton energy.
     * 
     * This function estimates the maximum proton energy by balancing all
     * energy cooling/sink times with the acceleration time using the value
     * proton_accel_factor (default 1).
     */
    void estimate_max_proton_energy();

    double get_estimated_electron_emax();
    double get_estimated_proton_emax();

    // #########################################################################
    // functions to profile the speed of the AM3 calculation
    // #########################################################################

    bool get_profile_timing();
    void set_profile_timing(bool new_value);
    vector<double> get_profiled_times();
    vector<string> get_profiled_time_labels();
    


};

#endif
