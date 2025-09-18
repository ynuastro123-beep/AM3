/**
 * @file BetheHeitler.h
 * @date 2023-06-17
 * 
 * Bethe-Heitler processes (classes) and related function/variables are calculated in this file.
 * In the simulation, the processes can be turned on/off via corresponding switches
 */


#ifndef BETHEHEITLER_H
#define BETHEHEITLER_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


/**
 * @class BH
 * @brief Class for Bethe-Heitler interactions.
 * 
 * This class contains Bethe-Heitler interactions as a part of the hadronic processes
 * 
 */
class BetheHeitler
{
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    /**
     * @brief Constructor for the BetheHeitler class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    BetheHeitler(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    Eigen::VectorXd
        QBH_LGen, //! Pairs from BH, EdN/dE in GeV
        ABHHadP;  //! continuous BH losses for protons
    std::shared_ptr<Eigen::MatrixXd> KER_BH_LOSS; //! BH losses as a function of proton and photon energies

    // Speed optimization for BH computation
    /**
     * @brief Updates the dimensions for the source term kernel.
     *
     * @param e_out_dim Number of outgoing electron grid points
     * @param photon_in_dim Number of incoming photon grid points
     */
    void update_dim_KERBH(int e_out_dim, int proton_in_dim, int photon_in_dim);
    std::shared_ptr<std::vector <Eigen::MatrixXf>> voM_KER_BH_LGen;/**< Vector of Matrix for el src term. */
    std::vector <Eigen::MatrixXf> vec_of_res_bh_opt;/**< Vector of intermediate results for fast calculation. */
    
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
     * @param n_el_out 1=full el out grid, 2=every 2nd el grid point + interpolation
     * @param proton_in_min max. target proton energy (default -XI=280 -> approx. m_e*c^2)
     * @param photon_in_max min. out. photon energy to include in BH calculation (default 100)
     */
    void reinitialize_empty_kernels(
        int rad_fast, int n_el_out, int proton_in_min, int photon_in_max); //! clear BH kernel

    /**
     * @brief Initialize kernels.
     * 
     * Parameters are important for allocating the matrices to the correct sizes
     *
     * @param rad_fast If true, use optimized version with parameters below
     * @param n_el_out 1=full el out grid, 2=every 2nd el grid point + interpolation
     * @param proton_in_min max. target proton energy (default -XI=280 -> approx. m_e*c^2)
     * @param photon_in_max min. out. photon energy to include in BH calculation (default 100)
     */
    void initialize_kernels(
        int rad, int cool, int rad_fast, int n_el_out, int proton_in_min, int photon_in_max); //! initialize kernel

    // Electron(/positron) source term
    /**
     * @brief Calculate reduced kernel for electron source term.
     * 
     * Cf. eq. A37 of Klinger et al. 2023
     * 
     * @param nelout 1=full electron out grid, 2=every 2nd electron grid point + interpolation
     * @param prinmin min. incoming proton energy to include in BH calculation (default 70)
     * @param phinmax max. target photon energy (default -XI=280 -> approx. m_e*c^2)
     */
    void Calc_BH_Rad(int nelout, int prinmin, int phinmax); //! electron/positron source terms 


    /**
     * @brief kernel for electron source term.
     * 
     * Cf. eq. A38 of Klinger et al. 2023
     * 
     * @param Ee (electron E) in m_e c^2
     * @param gp = (proton Lorentz factor) gamma_p
     * @param Eph = (photon E) in m_e c^2
     */
    double bh_kernal_elec_gen(double Ee, double gp, double Eph);

    // used in bh_kernal_elec_gen
    static double outer(double gp, double Ee, double omega);
    static double inner(double gp, double Ee, double omega, double E_);
    static double sigma_W(double omega, double E_, double ksi);
    static double RK4_4(              //! integration over last var, with other three fixed
        double (*ff)(double,double,double,double),
        double lower, double upper,   //! lower limit, upper limit
        double var0, double var1, double var2,//! first , second and third var values (fixed)
        const int N_BINS = 1000);
    static double RK4_3(              //! integration over last var, with other two fixed
        double (*ff)(double,double,double),
        double lower, double upper,   //! lower limit, upper limit
        double var0, double var1,     //! first , second var values (fixed)
        const int N_BINS = 1000);


    // Proton cooling term
    /**
     * @brief Calculate the proton cooling rate.
     *
     * Cf. eq. A39 of Klinger et al. 2023
     * 
     * return proton cooling term -> calc GBH, DBH -> used in ABHhad
     */
    void Calc_BH_Cool(); 
    
    /**
     * @brief Differential cross section of kernel
     *
     * Cf. eq. A39 of Klinger et al. 2023
     * 
     * @param gp Energy of incoming proton in units m_p c^2 
     * @param Eph Energy of incomin photon in GeV
     */
    double bh_kernal_proton_loss(double gp, double Eph);
    /**
     * @brief Function phi to calculate BH kernel
     *
     * Cf. eq. A40 of Klinger et al. 2023
     * 
     * @param x argument of function phi
     */
    double bh_eloss_kernal_semiana_phi(double x);

};

#endif