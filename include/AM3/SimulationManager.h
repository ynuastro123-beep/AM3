/**
 * @file SimulationManager.h
 * @date 2023-04-04
 * 
 * The core of AM3 (`class SimulationManager`), which integrates 
 *  - switches for physical processes (`class PhysicsHandler`), 
 *  - intermediate and working variables,
 *  - solvers 
 */

#ifndef SIMULATIONMANAGER_H
#define SIMULATIONMANAGER_H

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"
#include "Solver.h"
#include "PhysicsHandler.h"


/**
 * @class SimulationManager
 * @brief Class for Combining the parts of the simulation.
 *
 * This class controls the implementation of physical process, 
 * contains intermediate variables, and defines functions for particle
 * injections and interaction rate outputs. 
 * 
 * After creating the object of class `SimulationManager`,
 * the objects of class `RunParams` and class `PhysicsHandler` should be passed
 * to the constructor.
 * 
 */
class SimulationManager
{
public:
    RunParams &rp; //!< Object of class `RunParams`, initialized by the constructor. The class is defined in runparams.h
    AM3Arrays &dat;    //!< Object of class `AM3Arrays`, initialized by the constructor. The class is defined in runparams.h
    PhysicsHandler ph; //!< Object of class `PhysicsHandler`, initialized in the constructor.

    /**
     * @brief Constructor for the SimulationManager class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     */
    SimulationManager(RunParams &rp, AM3Arrays &dat);
    ~SimulationManager(); //< Destructor for the SimulationManager class.
    void update_verbosity(bool v); //< Updates the verbosity flag.

    void init_kernels(bool verbose); //!< Initialize solver algorithms with current process switch values.
    
    void init_shared_kernels(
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
        bool verbose
    ); //!< tbd const deosnt increase counter
    
    
    void clear_am3();//< reinit all solvers and reset arrays in modules and AM3Arrays to 0

    void clear_particle_densities();//< Reset all current densities
    
    // reset
    void ReInit_ProtonNeutron(); //< Reset all arrays related to protons/neutrons in SimulationManager
    void ReInit_Pion();//< Reset all arrays related to pions in SimulationManager
    void ReInit_Muon();//< Reset all arrays related to muons in SimulationManager
    void ReInit_Neutrino();//< Reset all arrays related to neutrinos in SimulationManager
    void ReInit_Lep();//< Reset all arrays related to pairs in SimulationManager
    void ReInit_Phot();//< Reset all arrays related to photons in SimulationManager

    
    void ReInit_Physics_Modules();//< reset all coefficients in modules to 0

    // #########################################################################
    // switches
    // #########################################################################
    
    
    void print_process_switches();//< prints a summary of all switches

    bool
        // change rp.powerlaw_injection_electrons_emax and rp.powerlaw_injection_protons_emax from cooling vs acceleration
        estimate_max_energies, // for protons and electrons

        process_parse_sed,                   // track secondaires and components?
        process_hadronic,                    // perform any hadronic calculation?
        process_merge_positrons_into_electrons, // merge positrons into electrons?
        process_escape,                // escape
        // expansion related
        process_adiabatic_cooling, // adiabatic cooling
        process_expansion, // density correction from expansion

        // synchrotron related
        process_electron_syn,      // electrons/positrons overall switch
        process_electron_syn_emission,   // e emission
        process_electron_syn_cooling,  // e cooling
        process_quantum_syn,     // e: 1=include quantum syn effect; 0=using classical formula only
        process_quantum_syn_cooling, // 1=include quantum corrections to syn cooling; 0=classical syn cooling of particles (all particles)
        process_ssa,      // synchrotron self-absorption with electrons
        process_proton_syn,      // protons overall switch
        process_proton_syn_emission,   // p emission
        process_proton_syn_cooling,  // p cooling
        process_muon_syn,     // muons overall switch
        process_muon_syn_emission,  // mu emission
        process_muon_syn_cooling, // mu cooling
        process_pion_syn,     // pions overall switch
        process_pion_syn_emission,  // pions emission
        process_pion_syn_cooling, // pions cooling

        // inverse Compton related
        process_electron_compton,            // electrons/positrons overall switch
        process_electron_compton_emission,         // e emission
        process_electron_compton_cooling,        // e cooling
        process_compton_photon_energy_loss, // photon loss term due to upscattering
        process_proton_compton,            // protons overall switch
        process_proton_compton_emission,         // p emission
        process_proton_compton_cooling,        // p cooling
        process_pion_compton,           // pions overall switch
        process_pion_compton_emission,        // pions emission
        process_pion_compton_cooling,       // pions cooling
        process_muon_compton,           // muons overall switch
        process_muon_compton_emission,        // mu emission
        process_muon_compton_cooling,       // mu cooling

        // secondary decay
        process_pion_decay,  // charged pion decay
        process_muon_decay,  // muons decay

        // pair production (gamma+gamma -> e- + e+)
        process_annihilation,               // overall switch for pair production
        process_annihilation_cooling,    // photon loss term from gamma+gamma -> e- + e+
        process_annihilation_emission,      // e+/- source term from gamma+gamma -> e- + e+

        // Bethe-Heitler
        process_bethe_heitler,         // overall switch for Bethe-Heitler
        process_bethe_heitler_emission,      // electron pair creation source term
        process_bethe_heitler_cooling,     // proton cooling term

        // p-gamma
        process_photopion,            // overall switch for p-gamma and cascading
        process_photopion_emission,         // pion creation source term
        process_photopion_cooling,        // proton cooling (loss) term
        process_photopion_photon_loss, // photon loss term

        // proton proton
        process_pp,
        process_pp_emission,
        process_pp_emission_pi0_into_cascade,
        process_pp_cooling,

        // how much output AM3 will print
        verbose;

    
    int optimize_compton_emission_emin; // minimum energy to be calculated for outgoing IC photon spectrum
    int optimize_compton_target_emax;  // maximum energy of incoming photons to be included
    bool optimize_compton_emission_grid;   // (1 or 2) use only nth kernel grid point for integration and interpolate
    bool optimize_compton_target_grid;    // (1 or 2) use only nth incoming photon grid point

    bool optimize_annihilation_pair_emission; // 8 bin approximation to kernel
    int annihilation_pair_emission_max_com_energy; // factor above threshold used as upper limit of integration for full kernel
        
    bool optimize_bethe_heitler_outgoing_pairs_grid; // (1 or 2) use only nth kernel grid point for integration and interpolate
    int optimize_bethe_heitler_incoming_protons_min;
    int optimize_bethe_heitler_target_photon_max; // maximum energy of incoming photons to be included

    bool optimize_photopion_target_photon_grid;   // (1 or 2) use only nth kernel grid point for integration
    int optimize_photopion_target_photon_max; // maximum energy of incoming photons to be included

    int
        pp_model_charged_pions, // Kelner et al. 2006: 0=SYBILL, 1=QGSJET
        pp_model_neutral_pions; // Kafexhiu et al. 2014: 0=SYBILL, 1=QGSJET, 2=Geant4, 3=Pythia8

    double pp_transition_energy_to_delta_approx; // transistion energy for pp, below which delta approx. is used

    // internal step counter
    int step_counter;

    bool solver_simpleqintegration;
    double
        // solver_threshold_cool:
        solver_threshold_cool_dom, solver_threshold_esc_dom,
        solver_threshold_matrix;

    // #########################################################################
    // solver algorithms
    // #########################################################################
    // initialize solver algorithms
    void Initialize_Solver_Algorithms();//< Initialise the SolverAlgorithms 
    void Delete_Solver_Algorithms();//< Delete the SolverAlgorithms 

    // solver pointer
    SolverAlgorithm *SA_proton; // protons
    SolverAlgorithm *SA_neutron; // protons

    SolverAlgorithm *SA_Pip; // pion plus
    SolverAlgorithm *SA_Pim; // pion minus
    SolverAlgorithm *SA_Pip_pg; // pion plus
    SolverAlgorithm *SA_Pim_pg; // pion minus
    SolverAlgorithm *SA_Pip_pp; // pion plus
    SolverAlgorithm *SA_Pim_pp; // pion minus

    SolverAlgorithm * SA_MpL; // muon plus left-hand
    SolverAlgorithm * SA_MpR; // muon plus right
    SolverAlgorithm * SA_MmL; // muon minus left
    SolverAlgorithm * SA_MmR; // muon minus right
    SolverAlgorithm * SA_MpL_pg; // muon plus left-hand
    SolverAlgorithm * SA_MpR_pg; // muon plus right
    SolverAlgorithm * SA_MmL_pg; // muon minus left
    SolverAlgorithm * SA_MmR_pg; // muon minus right
    SolverAlgorithm * SA_MpL_pp; // muon plus left-hand
    SolverAlgorithm * SA_MpR_pp; // muon plus right
    SolverAlgorithm * SA_MmL_pp; // muon minus left
    SolverAlgorithm * SA_MmR_pp; // muon minus right

    SolverAlgorithm *SA_nue; // electron neutrino
    SolverAlgorithm *SA_nueA; // anti electron neutrino
    SolverAlgorithm *SA_num; // muon neutrino
    SolverAlgorithm *SA_numA; // antimuon neutrino
    SolverAlgorithm *SA_nue_pg; // electron neutrino
    SolverAlgorithm *SA_nueA_pg; // anti electron neutrino
    SolverAlgorithm *SA_num_pg; // muon neutrino
    SolverAlgorithm *SA_numA_pg; // antimuon neutrino
    SolverAlgorithm *SA_nue_pp; // electron neutrino
    SolverAlgorithm *SA_nueA_pp; // anti electron neutrino
    SolverAlgorithm *SA_num_pp; // muon neutrino
    SolverAlgorithm *SA_numA_pp; // antimuon neutrino

    SolverAlgorithm * SA_e; // electron 
    SolverAlgorithm * SA_p; // positron
    SolverAlgorithm * SA_ep; // electron+positron (for merging both)

    // electron+positron by components
    SolverAlgorithm * SA_epin; // in = primary injection
    SolverAlgorithm * SA_epbh; // bh = Bethe-Heitler
    SolverAlgorithm * SA_eppair; // pair = pairs via photon-photon annihilation
    SolverAlgorithm * SA_eppg; // pg = pairs via decay of pgamma-muons
    SolverAlgorithm * SA_eppp; // pp = pairs via decay of protonproton-muons

    SolverAlgorithm *SA_g; // photon total
    SolverAlgorithm *SA_g1; // photon without external injected
    // photon components
    SolverAlgorithm *SA_ginsy; //
    SolverAlgorithm *SA_ginic; //
    SolverAlgorithm *SA_gpairsy;     //
    SolverAlgorithm *SA_gpairic;     //
    SolverAlgorithm *SA_gbhsy;     //
    SolverAlgorithm *SA_gbhic;     //
    SolverAlgorithm *SA_gpgsy;     //
    SolverAlgorithm *SA_gpgic;     //
    SolverAlgorithm *SA_gppsy;     //
    SolverAlgorithm *SA_gppic;     //
    SolverAlgorithm *SA_gpsy;     //
    SolverAlgorithm *SA_gpic;     //
    SolverAlgorithm *SA_gpisy;     //
    SolverAlgorithm *SA_gpiic;     //
    SolverAlgorithm *SA_gmusy;     //
    SolverAlgorithm *SA_gmuic;     // 
    SolverAlgorithm *SA_gpi0_pg;      //
    SolverAlgorithm *SA_gpi0_pp;      //
    SolverAlgorithm *SA_ginj;      //

    vector<SolverAlgorithm *> V_photonSolvers;

    // #########################################################################
    // evolve one step
    // #########################################################################
    
    void evolve_step();//< evolve all species for one time step
    // below: functions used in EvoleStep

    void Pass_LepG2HadG();//< pass photons from leptonic to hadronic grid
    void Calc_Coeff_proton_NTR();//< Calc. coefficients of protons and neutrons

    void Pass_Coeff_PRO();//< read out proton coef. from physics modules
    void Calc_PRO();//< evolve proton solver

    void Pass_Coeff_NTR();
    void Calc_NTR();

    void Calc_Coeff_PI();
    void Pass_Coeff_PI();
    void Calc_PI();

    void Calc_Coeff_MU();
    void Pass_Coeff_MU();
    void Calc_MU();

    void Calc_Coeff_NU();
    void Pass_Coeff_NU();
    void Calc_NU();

    void Calc_Coeff_Lep();
    void Pass_Coeff_Lep();
    void Calc_Lep(); // compute electron and positron evolution

    void Calc_Coeff_Phot();
    void Pass_Coeff_Phot();
    void Calc_Phot();

    // #########################################################################
    // update Bfield
    // #########################################################################
    // Initialize/Insert-new B field value during runtime
    // also re-computes syn kernels
    void Update_Mag_Field(double); 


    // #########################################################################
    // max. energies
    // #########################################################################
    // estimates the maximum lepton energy balancing energy losses and acceleration 
    void estimate_maximum_lepton_energy();
    // estimates the maximum proton energy balancing energy losses and acceleration 
    void estimate_maximum_proton_energy();



    // #########################################################################
    // arrays containing coefficients
    // #########################################################################


    /**
       * Naming rules for the following arrays:
       *    - a, af: escape term, corresponding to the alpha(x) function in eq 95 in Gao, Pohl and Walter, ApJ 843:109 (2017).
       *    - q, eps: injection term, corresponding to  epsilon(x) = EdN/dEdVdt in eq 95 in Gao, Pohl and Walter, ApJ 843:109 (2017).
       *    - in = primary injection; BH, bh = Bethe-Heitler (BH)
       * 
       * Particle species:
       *    - pro: protons
       *    - e, ele: electrons
       *    - gma: photons
       *    - pos: positrons
       *    - nu: neutrinos (total)
       *    - nue: electron neutrinos
       *    - nuea: anti-electron neutrinos
       *    - num: muon neutrinos
       *    - numa: anti muon neutrinos
       *    - ntr: neutrons
       * 
       * Units:
       *  - electrons, positrons, photons: energy in m_e c^2 units, length and time in SSC units
       *  - protons, neutrons, muons, neutrinos: energy = GeV, length = cm, time = s
       */


    vector<double>

        // -- proton
        apro, qpro, Apro,
        // -- neutron
        antr, qntr, Antr,
        // -- pions
        // total
        apip, qpip, Apip,
        apim, qpim, Apim,
        qpi0,
        // components
        qpip_pg, qpip_pp, qpip_ext,
        qpim_pg, qpim_pp, qpim_ext,
        qpi0_pg, qpi0_pp, qpi0_ext,

        // -- muons
        // total
        amu, Amu,
        qmupl, qmuml, qmupr, qmumr,
        // components
        qmupl_pg, qmuml_pg, qmupr_pg, qmumr_pg,
        qmupl_pp, qmuml_pp, qmupr_pp, qmumr_pp,
        qmupl_tot_dec, qmuml_tot_dec, qmupr_tot_dec, qmumr_tot_dec,
        qmupl_ext, qmuml_ext, qmupr_ext, qmumr_ext,


        // -- neutrinos
        // total
        anu, Anu, qnue, qnuea, qnum, qnuma,
        // components
        qnue_pg, qnuea_pg, qnum_pg, qnuma_pg,
        qnue_pp, qnuea_pp, qnum_pp, qnuma_pp,
        qnue_tot_dec, qnuea_tot_dec, qnum_tot_dec, qnuma_tot_dec,
        qnue_ext, qnuea_ext, qnum_ext, qnuma_ext,


        // electron terms
        ae, Ae, qele, qpos,
        // components
        qein, qebh, qepair, qepg, qepp,
        qpin, qpbh, qppair, qppg, qppp,
        qe_tot_dec, qp_tot_dec, 
        // combined electron + positron arrays
        qep, qepin, qepbh, qeppair, qeppg, qeppp,

        // photon terms
        agma, Agma, qgma, qgma1, qgma_save,
        qgma_inj, // external injection term
        agma_pg, // pgamma loss term

        // components
        qgma_sy,
        qgma_ic,

        qgma_insy,
        qgma_inic,
        qgma_bhsy,
        qgma_bhic,
        qgma_pairsy,
        qgma_pairic,
        qgma_pgsy,
        qgma_pgic,
        qgma_ppsy,
        qgma_ppic,
        qgma_pi0,
        qgma_pi0_pg,
        qgma_pi0_pp,
        qgma_psy,
        qgma_pic,
        qgma_pisy,
        qgma_piic,
        qgma_musy,
        qgma_muic,
        // all hadronic photon terms 
        qgma_had;

    // Containers to loop over all component arrays for computation of photons
    std::vector<std::reference_wrapper<std::vector<double>>> 
        Vec_all_photon_arrays, Vec_all_photon_source_arrays, 
        V_epssy, V_epsic, V_eps_H, V_LepEPs;

    // Containers to loop over all arrays for resetting them to 0
    std::vector<std::reference_wrapper<std::vector<double>>> 
        Vec_all_proton_neutron, Vec_all_pion, Vec_all_muon,
        Vec_all_neutrino, Vec_all_pair, Vec_all_photon;

    // timing
    bool profile_timing;//< switch to measure run times
    double timing[36];//< array containing run times

    // memory usage
    void estimate_memory_usage();
};


#endif
