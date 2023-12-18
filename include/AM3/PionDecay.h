
/**
 * @file PionDecay.h
 * @date 2023-04-13
 * CLass and functions related pion decays are calculated in this file.
 */

#ifndef PIONDECAY_H
#define PIONDECAY_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

/**
 * @class PionDecay
 * @brief Class for pion decay.
 *
 * This class includes the pion decay.
 * It provides kernels and convolution functions for muons and
 * neutrinos produced via pion decay. The sink due to decay is currently part 
 * of the solver.
 */
class PionDecay
{
  private:
    const RunParams &rp;
    AM3Arrays &dat;
  public:
    /**
     * @brief Constructor for the PionDecay class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    PionDecay(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    // decay times
    double charged_pion_decay_s; //!< charged pion life time in seconds
    double neutral_pion_decay_s; //!< neutral pion life time in seconds
    Eigen::VectorXd
        // muon source terms
        MpLGen, MpRGen, MmLGen, MmRGen,
        // neutrino source terms
        NUmGen_pi, NUmAGen_pi,
        // photon source terms
        QPI2GGen;

    
    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    /**
     * @brief Calculate the muon source terms into MpLGen, MpRGen, etc.
     *
     * charged pion decay
     * 
     * Cf. eq. A65, A66 and A67 of Klinger et al. 2023
     * 
     * @param Pip Vector of pion plus.
     * @param Pim Vector of pion minus.
     */
    void Calc_PItoMU(const std::vector<double> &Pip, const std::vector<double> &Pim);

    /**
     * @brief Calculate the neutrino source terms into NUmGen_pi, NUmAGen_pi
     *
     * charged pion decay
     * 
     * Cf. eq. A65, A66 and A68 of Klinger et al. 2023
     * 
     * @param Pip Vector of pion plus.
     * @param Pim Vector of pion minus.
     */
    void Calc_PItoNU(const std::vector<double> &Pip, const std::vector<double> &Pim);

    /**
     * @brief Calculate the photon source terms into QPI2GGen
     *
     * neutral pion decay
     * 
     * Cf. eq. A65, A66 and A69 of Klinger et al. 2023
     * 
     * @param Pip Vector of pion plus.
     * @param Pim Vector of pion minus.
     */
    void Calc_PItoG(const std::vector<double> &Pi0);

    // kernels
    Eigen::MatrixXd 
        // charged pion decay
        KER_FMU1, //! MpR, MmL generation
        KER_FMU2, //! MpL, MmR generation
        KER_FPi2NU, //! Num, NumA generation
        // neutral pion decay
        KER_FPi2G; //! gammas from pi0 decay

    /**
     * @brief  Reset kernels to 0.
     */
    void reinitialize_empty_kernels();
    
    /**
     * @brief Initialize kernels.
     *
     */
    void initialize_kernels();

    // kernels for charged pion decay
    // pions to muons
    /**
     * @brief function in pi->mu kernel.
     * 
     * Cf. eq. A67 of Klinger et al. 2023
     * 
     * @param x energy fraction E_mu/E_pi.
     */
    double FMu1(double x);
    /**
     * @brief function in pi->mu kernel.
     * 
     * Cf. eq. A67 of Klinger et al. 2023
     * 
     * @param x energy fraction E_mu/E_pi.
     */
    double FMu2(double x);
    // neutrino from pion decay
    /**
     * @brief function in pi->nu kernel.
     * 
     * Cf. eq. A67 and A68 of Klinger et al. 2023
     * 
     * @param x energy fraction E_nu/E_pi.
     */
    double FPi2NU(double x);

    // kernels for neutral pion decay
    /**
     * @brief function in pi0 -> photon kernel.
     * 
     * Cf. eq. A69 of Klinger et al. 2023
     * 
     * @param x energy fraction E_gamma/E_pi.
     */
    double FPi2G(double x);

};


#endif