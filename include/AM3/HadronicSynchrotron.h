/**
 * @file HadronicSynchrotron.h
 * @date 2023-06-17
 * @brief Class and functions related to synchrotron radiation from particles with hadronic energy grid (protons, pions, muons).
 *
 */

#ifndef HADRONICSYNCHROTRON_H
#define HADRONICSYNCHROTRON_H

#include <string>
#include <vector>
#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

using std::vector;
using std::string;

/**
 * @class SynP
 * @brief Class for proton, pion, and muon synchrotron radiation.
 *
 * This class calculates hadronic-grid-particles synchrotron radiation, 
 * including protons, pions, and muons.
 * Cooling is currently part of the solver.
 */
class SynP {
private:
    const RunParams &rp;
    AM3Arrays &dat;

public:
    /**
     * @brief Constructor for the SynP class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    SynP(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    double b_gauss; /**< Magnetic field strength in Gauss. */

    Eigen::VectorXd epsilonsyP; /**< Array for proton synchrotron radiation. */
    Eigen::VectorXd epsilonsyPi; /**< Array for charged pion synchrotron radiation. */
    Eigen::VectorXd epsilonsyMu; /**< Array for muon synchrotron radiation. */

    // Kernels
    Eigen::MatrixXd KER_PsyP; //!< Synchrotron emission kernels for protons
    Eigen::MatrixXd KER_PsyPi; //!< Synchrotron emission kernels for charged pions
    Eigen::MatrixXd KER_PsyMu; //!< Synchrotron emission kernels for muons

    /**
     * @brief Ultra-rel. version of the synchrotron kernel
     * 
     * Cf. eq. A3 of Klinger et al. 2023
     *
     * @param x Photon energy in GeV
     * @param pe Particle energy in GeV (p/pi/mu)
     * @param mass Particle mass in GeV (p/pi/mu)
     * @return The calculated syn_kernel_ultrarel value.
     */
    double syn_kernel_ultrarel(double x, double pe, double mass);

    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    /**
     * @brief Clear kernels for hadronic synchrotron radiation.
     */
    void reinitialize_empty_kernels();

    /**
     * @brief Initialize kernels for hadronic synchrotron radiation.
     *
     * @param rad_P If true, initialize the src term kernel for protons.
     * @param rad_Pi If true, initialize the src term kernel for pions.
     * @param rad_Mu If true, initialize the src term kernel for muons.
     */
    void initialize_kernels(bool rad_P, bool rad_Pi, bool rad_Mu);

    /**
     * @brief Calculate proton synchrotron spectrum.
     * 
     * Cf. eq. A2 of Klinger et al. 2023
     * 
     */
    void Calc_SY_PRO();

    /**
     * @brief Calculate pion synchrotron spectrum.
     * 
     * Cf. eq. A2 of Klinger et al. 2023
     */
    void Calc_SY_Pi();

    /**
     * @brief Calculate muon synchrotron spectrum.
     * 
     * Cf. eq. A2 of Klinger et al. 2023
     */
    void Calc_SY_Mu();
};

#endif
