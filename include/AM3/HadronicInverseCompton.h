/**
 * @file HadronicInverseCompton.h
 * @date 2023-06-17
 * 
 * Class and functions related to inverse Compton radiation from particles with hadronic energy grid (protons, pions, muons).
 * 
 */


#ifndef HADRONICINVERSECOMPTON_H
#define HADRONICINVERSECOMPTON_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"




/**
 * @class HadIC
 * @brief Class for hadronic-grid inverse Compton processes.
 *
 * This class contains hadronic-grid inverse Compton processes related to 
 * protons, pions, and muons.
 * Cooling is currently part of the solver.
 */
class HadIC {
private:
    const RunParams &rp;
    AM3Arrays &dat;

public:
    /**
     * @brief Constructor for the HadIC class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    HadIC(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    // kernels
    /**
     * @brief Arrays for IC radiation of proton, pion, and muon.
     */
    Eigen::VectorXd epsilonPIC; /**< proton inverse Compton rate. */
    Eigen::VectorXd epsilonPiIC; /**< pion inverse Compton rate. */
    Eigen::VectorXd epsilonMuIC; /**< muon inverse Compton rate. */

    // Small kernels for proton IC (delta approximation).
    Eigen::VectorXi deltaE_p; /**< Energy grid index shift for proton IC. */
    Eigen::VectorXi jmax_p;   /**< Maximum energy index (KN cutoff) for proton IC. */

    Eigen::VectorXi deltaE_pi; /**< Energy grid index shift for pion IC. */
    Eigen::VectorXi jmax_pi; /**< Maximum energy index (KN cutoff) for pion IC. */

    Eigen::VectorXi deltaE_mu; /**< Energy grid index shift for muon IC. */
    Eigen::VectorXi jmax_mu;   /**< Maximum energy index (KN cutoff) for muon IC. */

    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    /**
     * @brief Clear kernels for hadronic IC radiation.
     *
     * @param rad_P If true, initialize the src term kernel for protons.
     * @param rad_Pi If true, initialize the src term kernel for pions.
     * @param rad_Mu If true, initialize the src term kernel for muons.
     */
    void reinitialize_empty_kernels(bool rad_P, bool rad_Pi, bool rad_Mu);
    /**
     * @brief Initialize kernels for hadronic IC radiation.
     *
     * @param rad_P If true, initialize the src term kernel for protons.
     * @param rad_Pi If true, initialize the src term kernel for pions.
     * @param rad_Mu If true, initialize the src term kernel for muons.
     */
    void initialize_kernels(bool rad_P, bool rad_Pi, bool rad_Mu);

    /**
     * @brief Compute proton inverse Compton using delta IC kernel.
     * 
     * Cf. eq. A12 and A18 of Klinger et al. 2023
     */
    void Calc_PIC();

    /**
     * @brief Compute pion inverse Compton using delta IC kernel.
     * 
     * Cf. eq. A12 and A18 of Klinger et al. 2023
     */
    void Calc_PiIC();

    /**
     * @brief Compute muon inverse Compton using delta IC kernel.
     * 
     * Cf. eq. A12 and A18 of Klinger et al. 2023
     */
    void Calc_MuIC();

};

#endif