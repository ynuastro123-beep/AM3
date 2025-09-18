/**
 * @file InverseCompton.h
 * @date 2023-06-17
 * @brief Class and functions related to inverse Compton processes.
 */

#ifndef INVERSECOMPTON_H
#define INVERSECOMPTON_H

#include <string>
#include <vector>
#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

using std::vector;
using std::string;

/**
 * @class Comp
 * @brief Class for Compton Scattering.
 *
 * This class realizes inverse Compton scattering processes for electrons and 
 * positrons, including the photon emission and the photon IC loss term. 
 * Energy transfer from electron to photon (Compton scattering) is not included.
 * Electron cooling is currently part of the solver.
 * 
 */
class Comp {
private:
    const RunParams &rp;
    AM3Arrays &dat;
    int index_BIN_KN;
public:
    /**
     * @brief Constructor for the Comp class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    Comp(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch

    Eigen::VectorXd aficG; /**< Array for photon loss term */

    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    /**
     * @brief Reset kernels to 0.
     * 
     * Parameters are important for allocating the matrices to the correct sizes
     *
     * @param rad_fast If true, use optimized version with parameters below
     * @param n_photon_out 1=full photon out grid, 2=every 2nd photon grid point + interpolation
     * @param photon_out_min max. target photon energy (default -XI=280 -> approx. m_e*c^2)
     * @param n_photon_in 1=full target grid, 2=every 2nd target grid point
     * @param photon_in_max min. out. photon energy to include in IC calculation (default 100)
     */
    void reinitialize_empty_kernels(
        bool rad_fast,
        int n_photon_out, int photon_out_min, int n_photon_in, int photon_in_max
    );

    /**
     * @brief Initialize kernels.
     * 
     * This function initialises the kernels for the IC photon source and loss
     * terms. 
     *
     * @param rad If true, initialize the src term kernel
     * @param photonLoss If true, initialize the loss term kernel
     * @param rad_fast If true, use optimized version with parameters below
     * @param n_photon_out 1=full photon out grid, 2=every 2nd photon grid point + interpolation
     * @param photon_out_min max. target photon energy (default -XI=280 -> approx. m_e*c^2)
     * @param n_photon_in 1=full target grid, 2=every 2nd target grid point
     * @param photon_in_max min. out. photon energy to include in IC calculation (default 100)
     */
    void initialize_kernels(
        bool rad, bool photonLoss, bool rad_fast,
        int n_photon_out, int photon_out_min, int n_photon_in, int photon_in_max
    );

    // Speed optimization for leptonic IC computation
    /**
     * @brief Updates the dimensions for the source term kernel.
     *
     * @param k_phout_dim Number of outgoing photon grid points
     * @param i_phin_dim Number of incoming photon grid points
     */
    void update_dim_KERIC(int k_phout_dim, int i_phin_dim);
    std::shared_ptr<std::vector<Eigen::MatrixXf>> voM_KER_IC_s_diffG; /**< Vector of Matrix for photon src term. */
    std::vector<Eigen::MatrixXf> vec_of_res_opt; /**< Vector of intermediate results for fast calculation. */

    // Kernels
    std::shared_ptr<Eigen::MatrixXd> KER_IC_s_tot; /**< Kernel for photon IC loss term. */

    // Photon source term
    /**
     * @brief Calculate the pair emission photon source term.
     * 
     * Cf. eq. A12 and A13 of Klinger et al. 2023
     *
     * @param nphotout 1=full photon out grid, 2=every 2nd photon grid point + interpolation
     * @param nphotin 1=full target grid, 2=every 2nd target grid point
     * @param inmax max. target photon energy to include in IC calculation (default 100)
     * @param outmin min. out. photon energy (default -XI=280 -> approx. m_e*c^2)
     * @param V_phot_out_rate Vector of photon output rates.
     * @param V_elec_in Vector of input electrons.
     * @param only_first_component Flag to calculate only the first component.
     */
    void Calc_IC_Phot_Rad(
        int nphotout, int nphotin, int inmax, int outmin,
        std::vector<std::reference_wrapper<std::vector<double>>> &V_phot_out_rate,
        std::vector<std::reference_wrapper<std::vector<double>>> &V_elec_in,
        bool only_first_component);

    // Kernels
    /**
     * @brief Differential cross section of kernel for photon source term in Thomson approx.
     *
     * @param e Energy of incoming photon in units m_e c^2 
     * @param z Energy of outgoing photon in units m_e c^2 
     * @param g Lorentz factor of incoming electron
     */
    double s_diff_th(double e, double z, double g);
    
    /**
     * @brief Differential cross section of kernel for photon source term incl. KN terms.
     * 
     * Cf. eq. A14 of Klinger et al. 2023
     *
     * @param e Energy of incoming photon in units m_e c^2 
     * @param z Energy of outgoing photon in units m_e c^2 
     * @param g Lorentz factor of incoming electron
     */
    double s_diff_full(double e, double z, double g);
    
    /**
     * @brief Differential cross section of kernel for photon source term in KN regime - left.
     * 
     * Used in s_diff_full.
     * In the Klein-Nishina regime the kernel becomes very peaked around the 
     * electron energy. This is discretized in the code by a two bin,
     * approximation conserving energy and number of particles.
     * This is the formula for the lower energy bin (left to g=E_el/m_e c^2).
     *
     * @param e Energy of incoming photon in units m_e c^2 
     * @param g Lorentz factor of incoming electron
     */
    double s_diff_KN_L(double e, double g);
    /**
     * @brief Differential cross section of kernel for photon source term in KN regime - right.
     * 
     * Used in s_diff_full.
     * In the Klein-Nishina regime the kernel becomes very peaked around the 
     * electron energy. This is discretized in the code by a two bin,
     * approximation conserving energy and number of particles.
     * This is the formula for the higher energy bin (right to g=E_el/m_e c^2).
     *
     * @param e Energy of incoming photon in units m_e c^2 
     * @param g Lorentz factor of incoming electron
     */
    double s_diff_KN_R(double e, double g);

    // Photon loss term
    /**
     * @brief Calculate photon loss term due to IC upscattered photons.
     * 
     * Cf. eq. A17 of Klinger et al. 2023
     */
    void Calc_IC_Phot_Loss();

    // Kernels
    /**
     * @brief Total cross section of kernel for photon loss term in Thomson regime.
     * 
     * Limiting case used for numerical stability.
     *
     * @param L photon energy in electron rest frame (L=2*E_el*E_ph/(m_e*c^2)^2)
     */
    double s_tot_th(double L);
    /**
     * @brief Total cross section of kernel for photon loss term.
     * 
     * Cf. eq. A15 of Klinger et al. 2023
     *
     * @param L photon energy in electron rest frame (L=2*E_el*E_ph/(m_e*c^2)^2)
     */
    double s_tot_full(double L);
    /**
     * @brief Total cross section of kernel for photon loss term in KN regime.
     * 
     * Limiting case used for numerical stability. 
     *
     * @param L photon energy in electron rest frame (L=2*E_el*E_ph/(m_e*c^2)^2)
     */
    double s_tot_KN(double L);
};

#endif
