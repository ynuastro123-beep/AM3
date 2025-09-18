/**
 * @file PhotoPion.h
 * @date 2023-06-17
 * 
 * Class and functions related to pgamma interactions are calculated in this file.
 * 
 */
#ifndef PGAMMA_H
#define PGAMMA_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

/**
 * @class PhotoPion
 * @brief Class for photo-pion production.
 *
 * This class includes the pion source term, the loss and source terms for 
 * proton and neutron cooling and the photon loss term.
 */
class PhotoPion
{
    /**
   * This class contains hadronic processes related to p-gamma processes
   * 
   */
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    /**
     * @brief Constructor for the PhotoPion class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    PhotoPion(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    Eigen::VectorXd
        // proton / neutron cooling terms - reinjection
        QPG_PROGen, QPG_NTRGen, //EdN/dE with E in GeV
        // proton / neutron cooling terms - loss
        afPG_PRO, afPG_NTR,

        // total pion generation rate
        qpi0, qpip, qpim, 

        // radiation loss terms
        afPG_Rad;  //value passed to matr::ABHhad and BBHhad,only for protons

 
    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

    // kernels
    /**
     * @brief  Reset kernels to 0.
     */
    void reinitialize_empty_kernels(
      int radfast, int radfast_n_photon_in, int radfast_photon_in_max);
    /**
     * @brief Initialize kernels.
     *
     */
    void initialize_kernels(
      int rad, int cool, int photonLoss,
      int radfast, int radfast_n_photon_in, int radfast_photon_in_max);


    // photopion pion production
    /**
     * @brief resizes photopion pion-source kernel.
     * 
     * @param photon_in_dim Number of incoming photon grid points.
     */
    void update_dim_KERPGs(int photon_in_dim);
    std::shared_ptr<std::vector <Eigen::MatrixXf>> voM_KER_PhotoPion_res_PiGen;
    std::shared_ptr<std::vector <Eigen::MatrixXf>> voM_KER_PhotoPion_dir_PiGen;
    std::shared_ptr<std::vector <Eigen::MatrixXf>> voM_KER_PhotoPion_multi_PiGen;

    std::vector <Eigen::MatrixXf> vec_of_res_pgr_opt;
    std::vector <Eigen::MatrixXf> vec_of_res_pgd_opt;
    std::vector <Eigen::MatrixXf> vec_of_res_pgm_opt;

    std::shared_ptr<Eigen::MatrixXd>
        // p gamma: proton/neutron losses
        KER_FPGapn,   //PX
        KER_FPGara;   //XP

    double EigenRN; //! for renormalisation

    /**
     * @brief Calculates the loss term for protons and neutrons
     *
     * Cf. eq. A45 of Klinger et al. 2023
     * 
     */
    void Calc_PhotoPion_ProtonNeutronLoss();
    
    /**
     * @brief Calculates the reinjected protons/neutrons after 
     * a p-gamma interaction
     *
     * Cf. eq. A44 of Klinger et al. 2023
     * 
     * @param nphin 1=full target grid, 2=every 2nd target grid point.
     * @param phinmax max. target photon energy to include (default 280)
     */
    void Calc_PhotoPion_ProtonNeutronReinj(int nphin, int phinmax);
    
    /**
     * @brief Calculates the Photon loss term
     *
     * Cf. eq. A47 of Klinger et al. 2023
     */
    void Calc_PhotoPion_PhotonLoss();
    
    // Calculates the Radiation term
    /**
     * @brief Calculates the Radiation term (pion source term)
     *
     * Cf. eq. A44 of Klinger et al. 2023
     * 
     * @param nphin 1=full target grid, 2=every 2nd target grid point.
     * @param phinmax max. target photon energy to include (default 280)
     */
    void Calc_PhotoPion_Rad(int nphin, int phinmax);

    /**
     * @brief Convolve the Photo-pion kernel with the photon array
     * 
     * needs to be called before Calc_PhotoPion_ProtonNeutronLoss and 
     * Calc_PhotoPion_ProtonNeutronReinj
     * 
     * @param nphin 1=full target grid, 2=every 2nd target grid point.
     * @param phinmax max. target photon energy to include (default 280)
     */
    void Calc_PhotoPion_PhotonConvolution(int nphin, int phinmax);

    // functions and tables for kernels

    // ####### baryon resonances
    /**
     * @brief baryon resonances function in photo-pion kernel.
     * 
     * Cf. eq. A45 of Klinger et al. 2023
     * 
     * @param it interaction channel
     * @param y energy fraction E_pi/E_p.
     */
    double fres(int it, double y);
    // step function for fres

    /**
     * @brief baryon resonances: step function in photo-pion kernel.
     * 
     * @param x variable
     */
    double Theta(double x);

    // ###### direct channel
    /**
     * @brief direct channel function in photo-pion kernel.
     * 
     * Cf. eq. A45 of Klinger et al. 2023
     * 
     * @param it interaction channel
     * @param y energy fraction E_pi/E_p.
     */
    double fdir(int it, double y);
    /**
     * @brief direct channel function in photo-pion kernel.
     * 
     * @param it interaction channel
     * @param z z = 2*y 
     */
    double Idir(int it, double z);

    // multi-pion production channel
     /**
     * @brief multi-pion production channel function in photo-pion kernel.
     * 
     * Cf. eq. A45 of Klinger et al. 2023
     * 
     * @param it interaction channel
     * @param y energy fraction E_pi/E_p.
     */
    double fmult(int it, double y);

    /* IT1 = Resonances; IT2 = Direct; IT3 = Multi-Pion
	in IT1MpPi0: M = Multiplicity; p = incident proton; Pi0 = final neutral pion
	in IT1kai: kai = \chi is the energy fraction of one pion.
	in IT1kaiPN: kai = \chi is the E fraction of the proton/neutron */
    static double
        IT1Er[28],
        IT1Bout[28], IT1G[28], IT3sig[14],
        IT2Em[9], IT3Em[14], IT2Ex[9], IT3Ex[14],

        IT1kai[28], IT2kai[9], IT3kai[14],
        IT1kaiPN[28], IT2kaiPN[9], IT3kaiPN[14],
        IT1MpPi0[28], IT2MpPi0[9], IT3MpPi0[14],
        IT1MpPip[28], IT2MpPip[9], IT3MpPip[14],
        IT1MpPim[28], IT2MpPim[9], IT3MpPim[14],
        IT1MpPRO[28], IT2MpPRO[9], IT3MpPRO[14],
        IT1MpNTR[28], IT2MpNTR[9], IT3MpNTR[14],

        IT1MnPi0[28], IT2MnPi0[9], IT3MnPi0[14],
        IT1MnPip[28], IT2MnPip[9], IT3MnPip[14],
        IT1MnPim[28], IT2MnPim[9], IT3MnPim[14],
        IT1MnPRO[28], IT2MnPRO[9], IT3MnPRO[14],
        IT1MnNTR[28], IT2MnNTR[9], IT3MnNTR[14];

};
#endif