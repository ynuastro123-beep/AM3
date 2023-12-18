/**
 * @file MuonDecay.h
 * @date 2023-06-17
 * 
 * Class and functions related muon decays are calculated in this file.
 * 
 */


#ifndef MUONDECAY_H
#define MUONDECAY_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


/**
 * @class MuonDecay
 * @brief Class for muon decay.
 *
 * This class includes the muon decay.
 * It provides kernels and convolution functions for electrons/positrons and
 * neutrinos produced via muon decay. The sink due to decay is currently part 
 * of the solver.
 */
class MuonDecay
{
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    /**
     * @brief Constructor for the MuonDecay class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    MuonDecay(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    double mu_decay_s; //!< muon life time in seconds
    
    // Neutrino Gen arrays
    Eigen::VectorXd NUeGen_mu;/**< Array for electron neutrino source term */
    Eigen::VectorXd NUmGen_mu;/**< Array for muon neutrino source term */
    Eigen::VectorXd NUeAGen_mu;/**< Array for electron anti-neutrino source term */
    Eigen::VectorXd NUmAGen_mu;/**< Array for muon anti-neutrino source term */
    // pairs
    Eigen::VectorXd QMU2EGen_mu;/**< Array for electron source term */
    Eigen::VectorXd QMU2PGen_mu;/**< Array for positron source term */

    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    // kernels
    Eigen::MatrixXd KER_FMU2E; /**< kernel muons -> electrons/positrons */
    // muon neutrinos from muon decay
    Eigen::MatrixXd KER_FNU1p; /**< kernel mu+ -> mu neutrinos */
    Eigen::MatrixXd KER_FNU1m; /**< kernel mu- -> mu neutrinos */
    // electron neutrinos from muon decay
    Eigen::MatrixXd KER_FNU2p; /**< kernel mu+ -> e neutrinos */
    Eigen::MatrixXd KER_FNU2m; /**< kernel mu- -> e neutrinos */

    /**
     * @brief  Reset kernels to 0.
     */
    void reinitialize_empty_kernels();
    
    /**
     * @brief Initialize kernels.
     *
     */
    void initialize_kernels();


    // Neutrino source term
    /**
     * @brief Calculate the neutrino source terms into NUeGen_mu, NUeAGen_mu, etc.
     *
     * Cf. eq. A65, A66 and A70 of Klinger et al. 2023
     * 
     * @param MmL Vector of left-handed mu minus.
     * @param MpL Vector of left-handed mu plus.
     * @param MmR Vector of right-handed mu minus.
     * @param MpR Vector of right-handed mu plus.
     */
    void Calc_MUtoNU(
        const std::vector<double> &MmL, const std::vector<double> &MpL,
        const std::vector<double> &MmR, const std::vector<double> &MpR);
    // calculates the e+/- src terms from muon decays
    
    // Electron source term
    /**
     * @brief Calculate the electron source terms into QMU2EGen_mu, QMU2PGen_mu.
     *
     * Cf. eq. A65, A66 and A71 of Klinger et al. 2023
     * 
     * @param MmL Vector of left-handed mu minus.
     * @param MpL Vector of left-handed mu plus.
     * @param MmR Vector of right-handed mu minus.
     * @param MpR Vector of right-handed mu plus.
     */
    void Calc_MUtoE(
        const std::vector<double> &MmL, const std::vector<double> &MpL,
        const std::vector<double> &MmR, const std::vector<double> &MpR);


    // kernels for muon decay
    // neutrinos from muon decay
    /**
     * @brief function in mu->nu kernel.
     *
     * Cf. eq. A70 of Klinger et al. 2023
     * 
     * @param x energy fraction E_nu/E_mu.
     * @param h helicity - either +1 or -1.
     */
    double FNU1(double x, double h);
    /**
     * @brief function in mu->nu kernel.
     *
     * Cf. eq. A70 of Klinger et al. 2023
     * 
     * @param x energy fraction E_nu/E_mu.
     * @param h helicity - either +1 or -1.
     */
    double FNU2(double x, double h);

    // e+/- from muon decay
    /**
     * @brief function in mu->e+/- kernel.
     *
     * Cf. eq. A71 of Klinger et al. 2023
     * 
     * @param x energy fraction E_e/E_mu.
     */
    double FMU2E(double x);

};


#endif