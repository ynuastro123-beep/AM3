/**
 * @file AM3Arrays.h
 * @date 2023-03-14
 * Container for the particle spectra.
        
        After creating a RunParams object, we create an AM3Arrays
	    object with `AM3Arrays * dat = new AM3Arrays();`. This object will contain
	    the spectra of all particle species during the simulation 
	    runtime, which can be accessed with dedicated get functions.

        Spectrum form dN/dlnE/dV. Energy unit : m_e c^2. Volume unit: [sqrt(sigma_Thomson)]^3
        electron/positron energy of grid [i] : E = exp(i*D_X) m_e c^2
        photon energy of grid [i] : E = exp( (XI+i)*D_X ) m_e c^2
        proton energy of grid [i] : E = exp( (i*D_X ) GeV
 * 
 */

#ifndef AM3ARRAYS_H
#define AM3ARRAYS_H

#include "global_defs.h"
#include <vector>
#include "Eigen/Dense"

class AM3Arrays
{
  private:
    const double mec2_erg; //! convert electron rest mass to erg
    const double erg2eV;   //! convert erg to eV
  public:
    AM3Arrays();

    /**<
    Container for the particle spectra.

    After creating a RunParams object, we create an AM3Arrays
    object with `AM3Arrays * dat = new AM3Arrays();`. This object will contain
    the spectra of all particle species during the simulation 
    runtime, which can be accessed with dedicated get functions.
    */

    double dlnE; //! log energy grid step size 
    // energy grids for readout

    // lepton grid: E/(m_e c^2) = exp(i * dlnE) from i=0 to i=nbin_lep
    int nbins_lep; //! number of leptonic grid bins
    std::vector<double> egrid_lep; //! leptonic energy grid

    // photon grid: E/(m_e c^2) = exp( (i - ind_min_energy_pho) * dlnE) from i=0 to i=nbin_pho
    int nbins_pho; //! number of photon grid bins
    int ind_min_energy_pho; //! index shift of photon grid min. energy
    std::vector<double> egrid_pho; //! photon energy grid

    // hadronic grid: E/1GeV = exp(i * dlnE) from i=0 to i=nbin_had
    int nbins_had; //! number of hadronic grid bins
    std::vector<double> egrid_had; //! hadronic energy grid

    // neutrino grid: E/1GeV = exp( (i - ind_min_energy_nu) * dlnE) from i=0 to i=nbin_nu
    int nbins_nu; //! number of neutrino grid bins
    int ind_min_energy_nu; //! index shift of neutrino grid min. energy
    std::vector<double> egrid_nu; //! neutrino energy grid

    // ### energy grids for lepton/photon production in hadronic processes
    // -> anchored to 1GeV (i.e. at index 0: E = 1GeV)
    // -> starting at lower energies
    // -> extending up to maximum energy of leptonic/photon grid
    // "hadronic" lepton grid: E/1GeV = exp( (i - ind_min_energy_lep_hadgrid) * dlnE) from i=0 to i=nbin_lep_hadgrid
    int nbins_lep_hadgrid; //! number of leptonic grid bins with hadronic origin
    int ind_min_energy_lep_hadgrid; //! index shift of leptonic energy grid min. energy with hadronic origin
    std::vector<double> egrid_had_leptons; //! leptonic energy grid with hadronic origin

    // "hadronic" photon grid: E/1GeV = exp( (i - ind_min_energy_pho_hadgrid) * dlnE) from i=0 to i=nbin_pho_hadgrid
    int nbins_pho_hadgrid; //! number of photon grid bins with hadronic origin
    int ind_min_energy_pho_hadgrid; //! index shift of photon energy grid min. energy with hadronic origin
    std::vector<double> egrid_had_photons; //! photon energy grid with hadronic origin
    
    int index_BIN_KN;
    
    /**
     * @brief Update the energy grid to current grid specifications
     */
    void update_energy_grids();

    
    /**
     * @brief Update the energy grid parameters based on energy ranges
     * 
     * E_photon: [Egamma_min_eV, Emax_eV]
     * E_leptons: [m_e c^2, Emax_eV]
     * E_hadrons: [1 GeV, Emax_eV]
     * E_neutrinos: [Enu_min_eV, Emax_eV]
     *
     * @param Egamma_min_eV min. photon energy [eV]
     * @param Enu_min_eV min. neutrino energy [eV]
     * @param E_max_eV max. energy for all species [eV]
     */
    void update_energy_grid_parameters(
        double Egamma_min_eV, double Enu_min_eV, double E_max_eV);

    // protons, neutrons
    std::vector<double>
        protons, //!< proton density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        neutrons; //!< neutron density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

    // pions
    std::vector<double>
        pion_plus, //!< pion plus spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_minus, //!< pion minus density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_0, //!< neutral pion spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

        pion_plus_pg,  //!< p-gamma produced pion plus spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_minus_pg, //!< p-gamma produced pion minus density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_0_pg,     //!< p-gamma produced neutral pion spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

        pion_plus_pp,  //!< p-p produced pion plus spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_minus_pp, //!< p-p produced pion minus density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        pion_0_pp;     //!< p-p produced neutral pion spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

    // muons
    std::vector<double>
        muon_plus_left, //!< left positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_plus_right, //!< right positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_left, //!< left negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_right, //!< right negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
    
        muon_plus_left_pg, //!< p-gamma produced left positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_plus_right_pg, //!< p-gamma produced right positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_left_pg, //!< p-gamma produced left negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_right_pg, //!< p-gamma produced right negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

        muon_plus_left_pp, //!< p-p produced left positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_plus_right_pp, //!< p-p produced right positive muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_left_pp, //!< p-p produced left negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV
        muon_minus_right_pp; //!< p-p produced right negative muon density spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV

    // neutrinos
    std::vector<double>
        neutrino_el,  //!< electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_el_anti, //!< anti electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu,  //!< muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu_anti, //!< anti muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 

        neutrino_el_pg,  //!< p-gamma produced electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_el_anti_pg, //!< p-gamma produced anti electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu_pg,  //!< p-gamma produced muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu_anti_pg, //!< p-gamma produced anti muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 

        neutrino_el_pp,  //!< p-p produced electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_el_anti_pp, //!< p-p produced anti electron neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu_pp,  //!< p-p produced muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
        neutrino_mu_anti_pp; //!< p-p produced anti muon neutrino spectrum dN/dlnE/dV [cm^-3], x-axis: exp(i * D_X) GeV 
    
    // electrons, positrions
    std::vector<double>
        electrons,  //!< particle density spectrum dN/dlnE/dV of electrons in SSC units, x-axis: Lorentz factor = exp(i * D_X)
        positrons,  //!< particle density spectrum dN/dlnE/dV of positrons in SSC units, x-axis: Lorentz factor = exp(i * D_X)
        pairs,  //!< particle density spectrum dN/dlnE/dV of electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        
        pairs_in,   //!< particle density spectrum dN/dlnE/dV of injected electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2, in = primary + external injection
        pairs_bh,   //!< particle density spectrum dN/dlnE/dV of Bethe-Heitler produced electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2, bh = pairs via Bethe-Heitler
        pairs_pair, //!< particle density spectrum dN/dlnE/dV of pair produced electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2, pair = pair via photon-photon annihilation
        pairs_pg,   //!< particle density spectrum dN/dlnE/dV of p-gamma produced electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2, pair = pair via photon-photon annihilation, pg = e+ and e- via p-gamma-muon decays
        pairs_pp;   //!< particle density spectrum dN/dlnE/dV of p-p produced electrons and positrons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2, pair = pair via photon-photon annihilation, pg = e+ and e- via p-gamma-muon decays

    // photons
    std::vector<double>
        photons,  //!< particle density spectrum dN/dlnE/dV of photons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_except_injected, //!< particle density spectrum dN/dlnE/dV of all photons except the external ones, in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        
        photons_insy, //!< synchrotron photon density spectrum dN/dlnE/dV from injected photons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_inic, //!< inverse Compton photon density spectrum dN/dlnE/dV from injected photons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_bhsy, //!< synchrotron photon density spectrum dN/dlnE/dV from Bethe-Heitler pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_bhic, //!< inverse Compton photon density spectrum dN/dlnE/dV from Bethe-Heitler pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_pairsy,  //!< synchrotron photon density spectrum dN/dlnE/dV from gamma-gamma pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_pairic,  //!< inverse Compton photon density spectrum dN/dlnE/dV from gamma-gamma pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_pgsy, //!< synchrotron photon density spectrum dN/dlnE/dV from p-gamma pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_pgic, //!< inverse Comopton photon density spectrum dN/dlnE/dV from p-gamma pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_ppsy, //!< synchrotron photon density spectrum dN/dlnE/dV from p-p pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_ppic, //!< inverse Comopton photon density spectrum dN/dlnE/dV from p-p pairs in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_pi0,  //!< photon density spectrum dN/dlnE/dV from neutral pion decay in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_pi0_pg,  //!< photon density spectrum dN/dlnE/dV from p-gamma produced neutral pion decay in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_pi0_pp,  //!< photon density spectrum dN/dlnE/dV from p-p produced neutral pion decay in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        
        photons_psy,  //!< synchrotron photon density spectrum dN/dlnE/dV from protons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_pic,  //!< inverse Compton photon density spectrum dN/dlnE/dV from protons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        
        photons_pisy, //!< synchrotron photon density spectrum dN/dlnE/dV from charged pions in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_piic, //!< inverse Compton photon density spectrum dN/dlnE/dV from charged pions in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        
        photons_musy, //!< synchrotron photon density spectrum dN/dlnE/dV from muons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_muic, //!< inverse Compton photon density spectrum dN/dlnE/dV from muons in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2

        photons_inj, //!< injected photon density spectrum dN/dlnE/dV in SSC units, x-axis: exp((XI + i) * D_X) * m_e c^2
        photons_on_had_grid; // Radiation, dN/dE /GeV Unit in GeV, origin: NUXI

    
    std::vector<std::reference_wrapper<std::vector<double>>>
        arrays_on_had_grid, arrays_on_lep_grid, arrays_on_pho_grid, arrays_on_nu_grid;
    /**
     * @brief Initialises empty vectors for particle arrays
     */
    void init_empty_particle_arrays();
    /**
     * @brief Resizes vectors for particle arrays to current grid specifications
     */
    void resize_particle_arrays();

    /**
     * @brief Sets all particle arrays to 0
     */
    void clear_all_particle_arrays(); //! Member function fo clear all particle arrays
   
    // functions to switch between grids with different origin 
    // (shift by fraction of bin size)

    /**
     * @brief Shift array from hadronic to leptonic grid
     * 
     * weighted average on leptonic grid, from array on hadronic grid
     * Useful: multiply a src term with 1/Rate_SSC_CGS 
     * and an alpha term with T_SSC_CGS
     *
     * @param i index on hadronic grid
     * @param val array on hadronic grid
     * @param nmin minimum index on hadronic grid
     * @param nmax maximum index on hadronic grid
     * @return Weighted value of val array on leptonic grid
     */
    double Grid_Had2Lep(int i, std::vector<double> val, int nmin, int nmax);
    /**
     * @brief Shift array from leptonic to hadronic grid
     * 
     * weighted average on hadronic grid, from array on leptonic grid
     * Useful: multiply a density with n_SSC_CGS
     *
     * @param i index on leptonic grid
     * @param val array on leptonic grid
     * @param nmin minimum index on leptonic grid
     * @param nmax maximum index on leptonic grid
     * @return Weighted value of val array on hadronic grid
     */
    double Grid_Lep2Had(int i, std::vector<double> val, int nmin, int nmax);

    // overload with Eigen
    double Grid_Lep2Had(int i, Eigen::VectorXd &val, int nmin, int nmax);
    double Grid_Had2Lep(int i, Eigen::VectorXd &val, int nmin, int nmax);
    
    // energy to index conversion
    int eV_to_lep_grid_index(double E_eV);
    int eV_to_photon_grid_index(double E_eV);
    int eV_to_had_grid_index(double E_eV);
    int eV_to_neutrino_grid_index(double E_eV);
};

#endif
