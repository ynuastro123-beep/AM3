/**
 * @file Synchrotron.h
 * @date 2023-09-15
 * 
 * Class and functions related to electron synchrotron are calculated in this file.
 * 
 */

#ifndef SYNCHROTRON_H
#define SYNCHROTRON_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


/**
 * @class Syn
 * @brief Class for Electron Synchrotron Processes.
 *
 * This class includes Electron synchrotron processes.
 * It provides kernels and convolution functions for photons produced via 
 * synchrotron radiation as well as the photon loss term from synchrotron 
 * self-absorption. Electron cooling is currently part of the solver.
 */
class Syn {
private:
    RunParams &rp; //!< RunParams object
    AM3Arrays &dat; //!< AM3Arrays object

public:
    /**
     * @brief Constructor for the Syn class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    Syn(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch

    // Arrays
    vector<double> afsyG; /**< Array for synchrotron self-absorption rate */
    
    // Kernels
    /**< Syn. Kernel array. Not const since Update_Mag_Field has to modify it. */
    Eigen::MatrixXd KER_PsyU; // photons, leptons

    double b_gauss; /**< Magnetic field in Gauss */
    double coeff_abs; /**< lambda_C^3 / (8pi) in internal units */

    /**
     * @brief Ultra-rel. version of the synchrotron kernel
     * 
     * Cf. eq. A3 of Gao et al. 2023
     *
     * @param x Photon energy E/mec2
     * @param g Electron Lorentz factor E/mec2
     * @return The calculated syn_kernel_ultrarel value.
     */
    double syn_kernel_ultrarel(double x, double g);


    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    /**
     * @brief  Reset kernels to 0.
     */
    void reinitialize_empty_kernels();

    /**
     * @brief Initialize kernels.
     *
     * @param qsyn Switch for quantum syn. treatment
     */
    void initialize_kernels(bool qsyn);

    /**
     * @brief Calculate quantum synchrotron emergence rate.
     *
     * This function calculates the synchrotron emergence rate EdN/dE/dt
     * in units of s^-1 at E_phot=epsilon for a single electron at gamma_e.
     * In classical limit, Q_Qsyn_avg() = syn_kernel_ultrarel()/T_SSC_CGS.
     * Cf. eq. A9 of Gao et al. 2023
     *
     * @param gamma_e Electron Lorentz factor.
     * @param epsilon Photon energy in units of m_e c^2.
     * @param bin_width Grid spacing (to compute bin-averaged value if the function is highly spiked).
     * @param N_INTG Number of integration bins. 6 is sufficient
     * @return The calculated synchrotron emergence rate in unit s^-1 
     */
    double Q_Qsyn_avg(double gamma_e, double epsilon, const double bin_width, const int N_INTG);

    /**
     * @brief Calculate I_Qsyn_avg. Used in Q_Qsyn_avg
     *
     * @param b_ratio Parameter b_ratio.
     * @param gamma_e Electron Lorentz factor.
     * @param epsilon Photon energy in units of m_e c^2.
     * @param bin_width Grid spacing (to compute bin-averaged value).
     * @param N_INTG Number of integration bins.
     * @return The calculated I_Qsyn_avg value.
     */
    double I_Qsyn_avg(double b_ratio, double gamma_e, double epsilon, const double bin_width, const int N_INTG);

    /**
     * @brief Calculate I_Qsyn_mu_1. Used by I_Qsyn_avg
     *
     * @param mu Parameter mu.
     * @param b_ratio Parameter b_ratio.
     * @param gamma_e Electron Lorentz factor.
     * @param epsilon Photon energy in units of m_e c^2.
     * @return The calculated I_Qsyn_mu_1 value.
     */
    static double I_Qsyn_mu_1(double mu, double b_ratio, double gamma_e, double epsilon);

    /**
     * @brief Calculate I_Qsyn_mu_2. Used by I_Qsyn_avg
     *
     * @param mu Parameter mu.
     * @param b_ratio Parameter b_ratio.
     * @param gamma_e Electron Lorentz factor.
     * @param epsilon Photon energy in units of m_e c^2.
     * @return The calculated I_Qsyn_mu_2 value.
     */
    static double I_Qsyn_mu_2(double mu, double b_ratio, double gamma_e, double epsilon);

    /**
     * @brief Calculate synchrotron photon emission.
     * 
     * Cf. eq. A2 of Gao et al. 2023
     *
     * @param V_phot_out_rate Vector of photon output rates.
     * @param V_elec_in Vector of input electrons.
     * @param only_first_component Flag to calculate only the first component.
     */
    void Calc_SY_Phot_Emit(
        std::vector<std::reference_wrapper<std::vector<double>>> &V_phot_out_rate,
        std::vector<std::reference_wrapper<std::vector<double>>> &V_elec_in,
        bool only_first_component);

    /**
     * @brief Calculate synchrotron-self absorption photon loss.
     * 
     * Cf. eq. A8 of Gao et al. 2023
     */
    void Calc_SY_Phot_Sink();
};

#endif
