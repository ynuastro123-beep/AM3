/**
 * @file PairProduction.h
 * @date 2023-06-17
 * 
 * Class and functions related to photon-photon pair production
 * 
 */


#ifndef PAIRPRODUCTION_H
#define PAIRPRODUCTION_H

#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


/**
 * @class Pair
 * @brief Class for electron-positron pair production and feedback processes.
 *
 * This class contains electron-positron pair production from gamma-gamma annihilation
 * and feedback to the radiation field via electron-positron annihilation.
 */
class Pair {
private:
    const RunParams &rp;
    AM3Arrays &dat;
    int index_CRIT_KN;

public:
    /**
     * @brief Constructor for the Pair class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    Pair(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch

    
    Eigen::VectorXd afpairG; /**< Array for electron-positron pair production photon loss rate. */
    Eigen::VectorXd epspairL; /**< Array for pair production electron feedback. */
    Eigen::VectorXd PP_NG; /**< Array shortcut dN_ph/dE_ph / E_ph */

    std::shared_ptr<Eigen::MatrixXd> KER_phibarD; //!< Pair production photon losses kernel
    std::shared_ptr<std::vector<Eigen::MatrixXd>> KER_RggD1pair; //!< Full pair production kernel

    std::shared_ptr<Eigen::VectorXi> KER_outerPP; //!< lower integration limit outer integral R_gg
    std::shared_ptr<Eigen::MatrixXi> KER_innerPP; //!< lower integration limit inner integral R_gg
    
    
    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();


    // kernels
    /**
     * @brief  Reset kernels to 0.
     * 
     * @param feedback_8bin If true, use 8 bin approximation for e+/- feedback.
     */
    void reinitialize_empty_kernels(bool feedback_8bin);
    
    /**
     * @brief Initialize pair production kernels.
     *
     * @param photonLoss If true, initialise photon loss term kernel.
     * @param feedback If true, initialise e+/- feedback kernel.
     * @param feedback_8bin If true, use 8 bin approximation for e+/- feedback.
     */
    void initialize_kernels(bool photonLoss, bool feedback, bool feedback_8bin);

    // photon loss 
    /**
     * @brief Calculate pair production photon losses.
     * 
     * Cf. eq. A31 of Klinger et al. 2023
     */
    void Calc_Pair_Phot();
    // kernel
    /**
     * @brief Function in cross section. 
     * 
     * Cf. eq. A33 of Klinger et al. 2023
     *
     * @param a photon energy 1
     * @param b photon energy 2
     * @return The calculated phibar value.
     */
    double phibar(double a, double b);
    /**
     * @brief Approximation to phibar
     *
     * @param s Parameter s.
     * @return The calculated phibar1 value.
     */
    double phibar1(double s);
    /**
     * @brief Approximation to phibar
     *
     * @param s Parameter s.
     * @param w Parameter w.
     * @return The calculated phibar2 value.
     */
    double phibar2(double s, double w);    
    /**
     * @brief Approximation to phibar
     *
     * @param s Parameter s.
     * @return The calculated phibar3 value.
     */
    double phibar3(double s);
    /**
     * @brief Function in phibar2 approx.
     *
     * @param w Parameter w.
     * @return The calculated phibar3 value.
     */
    double phisum(double w);

    // electron source terms
    
    /**
     * @brief Calculate electron source terms using full kernel integration.
     * 
     * Cf. eq. A24 of Klinger et al. 2023
     */
    void Calc_Pair_Lep(int max_com_energy_factor);

    /**
     * @brief Calculate electron source terms using an 8-bin approximation.
     * 
     * Cf. eq. A36 of Klinger et al. 2023
     */
    void Calc_Pair_Lep_OPT();

    /**
     * @brief Calculate inner integration limit for the R_gg kernel.
     * 
     * Cf. eq. A30 of Klinger et al. 2023
     *
     * @param x photon energy per m_e c^2
     * @param gm Lorentz factor of electron
     * @return The calculated inner integration limit.
     */
    int innerPP(double x, double gm);
    
    /**
     * @brief Calculate outer integration limit for the R_GG kernel.
     * 
     * Cf. eq. A30 of Klinger et al. 2023
     *
     * @param i index of Lorentz factor of electron
     * @return The calculated outer integration limit.
     */
    int outerPP(int i);

    /**
     * @brief Calculate xL.
     * 
     * @param gm The gamma value.
     * @return The calculated xL value.
     */
    double xL(double gm);

    /**
     * @brief Calculate gmA.
     * 
     * @param x The x value.
     * @return The calculated gmA value.
     */
    double gmA(double x);

    /**
     * @brief Calculate gmB.
     * 
     * @param x The x value.
     * @return The calculated gmB value.
     */
    double gmB(double x);

    /**
     * @brief Calculate Fpp_m.
     * 
     * @param x The x value.
     * @param gp The gp value.
     * @return The calculated Fpp_m value.
     */
    double Fpp_m(double x, double gp);

    /**
     * @brief Calculate Fpp_p.
     * 
     * @param x The x value.
     * @param gp The gp value.
     * @return The calculated Fpp_p value.
     */
    double Fpp_p(double x, double gp);



    // calculation of kernel functions below
    /**
     * @brief Calculate electron feedback kernel.
     * 
     * @param gm The gamma value.
     * @param x The x value.
     * @param x1 The x1 value.
     * @return The calculated RggD1 value.
     */
    double RggD1(double gm, double x, double x1);

    /**
     * @brief Calculate XcmU.
     * 
     * @param gm The gamma value.
     * @param x The x value.
     * @param x1 The x1 value.
     * @return The calculated XcmU value.
     */
    double XcmU(double gm, double x, double x1);

    /**
     * @brief Calculate XcmL.
     * 
     * @param gm The gamma value.
     * @param x The x value.
     * @param x1 The x1 value.
     * @return The calculated XcmL value.
     */
    double XcmL(double gm, double x, double x1);

    /**
     * @brief Calculate TD2.
     * 
     * @param gm The gamma value.
     * @param x The x value.
     * @param x1 The x1 value.
     * @param xcm The Xcm value.
     * @return The calculated TD2 value.
     */
    double TD2(double gm, double x, double x1, double xcm);

    /**
     * @brief Calculate A_A0_h.
     * 
     * @param h The h value.
     * @return The calculated A_A0_h value.
     */
    double A_A0_h(double h);


    double A0V[2101], A_A0_hV[2101]; //!< Help arrays
    /**
     * @brief Calculate A0.
     * 
     * @param h The h value.
     * @return The calculated A0 value.
     */
    double A0(double h);
    /**
     * @brief Calculate A0f.
     * 
     * used to write into A0V, A_A0_hV in constructor
     * 
     * @param h The h value.
     * @return The calculated A0f value.
     */
    double A0f(double h);

    /**
     * @brief Calculate A_A0_hf.
     * 
     * used to write into A0V, A_A0_hV in constructor
     * 
     * @param h The h value.
     * @return The calculated A_A0_hf value.
     */
    double A_A0_hf(double h);

};


#endif
