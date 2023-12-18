/**
 * @file ProtonProton.h
 * @date 2023-06-17
 * 
 * Class and functions related to pgamma interactions are realized in this file.
 * 
 */
#ifndef PROTONPROTON_H
#define PROTONPROTON_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"

/**
 * @class ProtonProton
 * @brief Class for inelastic proton proton interactions.
 * 
 */
class ProtonProton
{
  private:
    const RunParams &rp;
    AM3Arrays &dat;

    double
      E_trans,  //!< transition energy from delta to full treament
      K_pi; //!< multiplicity at transition

    Eigen::VectorXd
        sigma_inel_pipm, //!< inel. cross section
        sigma_inel_pi0,  //!< inel. cross section

        egrid_shifted,           //!< shifted grid for pions
        sigma_inel_pipm_shifted, //!< inel. cross section shifted for delta approx.
        sigma_inel_pi0_shifted,  //!< inel. cross section shifted for delta approx.

        kappa_prot_pipm, //!< multiplicity charged pions
        kappa_prot_pi0;  //!< multiplicity neutral pions

    Eigen::MatrixXd
      F_pipm, //!< redistribution function charged pions
      F_pi0, //!< redistribution function neutral pions

      KER_PP2Pipm, //!< kernel for pp -> charged pions
      KER_PP2Pi0, //!< kernel for pp -> neutral pions
      KER_FP2Pi02GG; //!< combined kernel for pp -> photons

    int pp_model_charged_pions; //!< which parameterisation to use for Kelner et al.
    int pp_model_neutral_pions; //!< which parameterisation to use for Kafexhiu et al.

  public:
    /**
     * @brief Constructor for the BetheHeitler class.
     *
     * @param rp Reference to RunParams object.
     * @param dat Reference to AM3Arrays object.
     * @param verbose Flag indicating verbosity.
     */
    ProtonProton(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose; //!< internal verbosity switch
    
    Eigen::VectorXd
        qpi0, qpip, qpim, //!< pion source terms
        APP_PRO, //!< proton cooling term
        // Kafexhiu et al. 14 treatment
        epsilon_gamma_p2pi02GG; //<! photon source term

 
    /**
     * @brief Reset internal arrays to 0.
     */
    void clear_internal_arrays();

     /**
     * @brief Reset kernels to 0.
     */
    void reinitialize_empty_kernels();

     /**
     * @brief Initialize kernels.
     * 
     * Parameters are important for allocating the matrices to the correct sizes
     *
     * @param pi0_into_cascade if True, use Kelner++06 treatment for pi0, otherwise Kafexhiu++14
     * @param EtransGeV transition energy from delta to full treatment
     * @param pp_model_charged_pions integer giving the model for Kelner++06 treatment (QGSJET/SIBYLL)
     * @param pp_model_neutral_pions integer giving the model for Kafexhiu++14 treatment (QGSJET/SIBYLL/Pythia/Geant4)
     */
    void initialize_kernels(
      bool pi0_into_cascade, double EtransGeV, int pp_model_charged_pions, 
      int pp_model_neutral_pions);

    // inelastic cross section from Kelner et al. 2006
    /**
     * @brief inelastic cross section from Kelner et al. 2006
     * 
     * Cf. eq. A52 of Klinger et al. 2023
     * 
     * @param Eproton (proton E) in GeV
     * @param mpi pion mass (pi+/- or pi0)
     */
    double sigma_inel_Kafexhiu(double Eproton, double mpi);

    /**
     * @brief Calculate source term for pions.
     * 
     * Cf. eq. A48 of Klinger et al. 2023
     * 
     * @param pi0_into_cascade if True, use Kelner++06 treatment for pi0, otherwise Kafexhiu++14
     */
    void Calc_PP_PionSrc(bool pi0_into_cascade);

    /**
     * @brief Calculate loss term for protons.
     * 
     * Cf. eq. A57 of Klinger et al. 2023
     */
    void Calc_PP_ProtonLoss();
    


    // Kafexhiu et al. 14: p+p -> pi0 -> gamma + gamma (1 combined kernel)
    double Tp_th; //!< threshold for pi0

    /**
     * @brief Calculate direct photon source term.
     * 
     * Cf. eq. A58 of Klinger et al. 2023
     */
    void Calc_PP_P2Pi02GG();

    /**
     * Calculate the differential cross section for pp->pi0->gamma-ray.
     *
     * This function calculates the pp->pi0->gamma-ray differential cross section
     * function. It includes experimental data for Tp < 1 GeV,
     * Geant4 for 1 <= Tp <= 100 GeV and SIBYLL for Tp > 100 GeV
     *
     * @param Eproton - Proton energy in the LAB frame in [GeV]
     * @param Egamma - Energy of the gamma-ray in [GeV]
     * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
     */
    double dsigma_dEgamma_SIBYLL(double Eproton, double Egamma);
    /**
     * Calculate the differential cross section for pp->pi0->gamma-ray.
     *
     * This function calculates the pp->pi0->gamma-ray differential cross section
     * function. It includes experimental data for Tp < 1 GeV,
     * Geant4 for 1 <= Tp <= 100 GeV and QGSJET for Tp > 100 GeV
     *
     * @param Eproton - Proton energy in the LAB frame in [GeV]
     * @param Egamma - Energy of the gamma-ray in [GeV]
     * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
     */
    double dsigma_dEgamma_QGSJET(double Eproton, double Egamma);
    /**
     * Calculate the differential cross section for pp->pi0->gamma-ray.
     *
     * This function calculates the pp->pi0->gamma-ray differential cross section
     * function. It includes experimental data for Tp < 1 GeV and QGSJET for Tp >= 1 GeV.
     *
     * @param Eproton - Proton energy in the LAB frame in [GeV]
     * @param Egamma - Energy of the gamma-ray in [GeV]
     * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
     */
    double dsigma_dEgamma_Geant4(double Eproton, double Egamma);
    /**
     * Calculate the differential cross section for pp->pi0->gamma-ray.
     *
     * This function calculates the pp->pi0->gamma-ray differential cross section
     * function. It includes experimental data for Tp < 1 GeV,
     *  Geant4 for 1 <= Tp <= 50 GeV and Pythia8 for Tp > 50 GeV
     *
     * @param Eproton - Proton energy in the LAB frame in [GeV]
     * @param Egamma - Energy of the gamma-ray in [GeV]
     * @return dsigma_dEgamma - Differential cross section in [cm^2/GeV]
     */
    double dsigma_dEgamma_Pythia(double Eproton, double Egamma);

    /**
     * Calculate the peak value of the gamma-ray differential cross section.
     *
     * This function calculates the peak value of the gamma-ray differential cross section
     * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
     * 1 <= Tp <= 100 GeV, it's based on Geant4, and for Tp > 100 GeV, it's based on SIBYLL.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
     */
    double Amax_SIBYLL(double Tp);
    /**
     * Calculate the peak value of the gamma-ray differential cross section.
     *
     * This function calculates the peak value of the gamma-ray differential cross section
     * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
     * 1 <= Tp <= 100 GeV, it's based on Geant4, and for Tp > 100 GeV, it's based on QGSJET.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
     */
    double Amax_QGSJET(double Tp);
    /**
     * Calculate the peak value of the gamma-ray differential cross section.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
     */
    double Amax_Geant4(double Tp);
    /**
     * Calculate the peak value of the gamma-ray differential cross section.
     *
     * This function calculates the peak value of the gamma-ray differential cross section
     * for a specific Tp. For Tp < 1 GeV, it's based on the experimental data. For
     * 1 <= Tp <= 50 GeV, it's based on Geant4, and for Tp > 50 GeV, it's based on Pythia8.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Amax - Peak of the gamma-ray differential cross section in [mb/GeV]
     */
    double Amax_Pythia(double Tp);

    /**
     * Calculate the shape of the gamma-ray differential cross section function.
     *
     * This function calculates the shape of the gamma-ray differential cross section
     * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
     * Geant4 for 1 <= Tp <= 100 GeV, and SIBYLL for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @param Egamma - Gamma-ray energy in [GeV]
     * @return FF - Shape of the gamma-ray spectrum (unitless)
     */
    double F_SIBYLL(double Tp, double Egamma);
    /**
     * Calculate the shape of the gamma-ray differential cross section function.
     *
     * This function calculates the shape of the gamma-ray differential cross section
     * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
     * Geant4 for 1 <= Tp <= 100 GeV, and QGSJET for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @param Egamma - Gamma-ray energy in [GeV]
     * @return FF - Shape of the gamma-ray spectrum (unitless)
     */
    double F_QGSJET(double Tp, double Egamma);
    /**
     * Calculate the shape of the gamma-ray differential cross section function.
     *
     * This function calculates the shape of the gamma-ray
     * differential cross section function for a specific Tp.
     * This function includes the experimental data for Tp < 1 GeV
     * and Geant4 for Tp >= 1 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @param Egamma - Energy of the gamma-ray in [GeV]
     * @return FF - Shape of the gamma-ray spectrum (unitless)
     */
    double F_Geant4(double Tp, double Egamma);
    /**
     * Calculate the shape of the gamma-ray differential cross section function.
     *
     * This function calculates the shape of the gamma-ray differential cross section
     * function for a specific Tp. It includes the experimental data for Tp < 1 GeV,
     * Geant4 for 1 <= Tp <= 50 GeV, and Pythia8 for Tp > 50 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @param Egamma - Gamma-ray energy in [GeV]
     * @return FF - Shape of the gamma-ray spectrum (unitless)
     */
    double F_Pythia(double Tp, double Egamma);

    /**
     * Calculate the pi0 production cross section.
     *
     * This function calculates the pi0 production cross section by using
     * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 100 GeV,
     * and SIBYLL multiplicity for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_pi0 - Pi0 production cross section in [mb]
     */
    double sigma_pi_SIBYLL(double Tp);
    /**
     * Calculate the pi0 production cross section.
     *
     * This function calculates the pi0 production cross section by using
     * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 100 GeV,
     * and QGSJET multiplicity for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_pi0 - Pi0 production cross section in [mb]
     */
    double sigma_pi_QGSJET(double Tp);
    /**
     * Calculate the pi0 production cross section using experimental data and Geant4.
     *
     * This function calculates the pi0 production cross section
     * by using experimental data for Tp <= 2 GeV and Geant4
     * multiplicity for Tp > 2 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_pi0 - Pi0 production cross section in [mb]
     */
    double sigma_pi_Geant4(double Tp);
    /**
     * Calculate the pi0 production cross section.
     *
     * This function calculates the pi0 production cross section by using
     * experimental data for Tp <= 2 GeV, Geant4 multiplicity for 2 < Tp <= 50 GeV,
     * and Pythia8 multiplicity for Tp > 50 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_pi0 - Pi0 production cross section in [mb]
     */
    double sigma_pi_Pythia(double Tp);

    /**
     * Calculate the one pi0 production cross section for Tp <= 2 GeV.
     *
     * This function calculates the one pi0 production cross section
     * for Tp <= 2 GeV. The channel included is pp -> pp(pi0).
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_1_pi - One pi0 production cross section in [mb]
     */
    double sigma_1_pi(double Tp);
    
    /**
     * Calculate the two pion production cross section for Tp <= 2 GeV.
     *
     * This function calculates the two pion production cross section
     * for Tp <= 2 GeV. The channels included here are:
     * 1) p+p -> p+n +(pi+)+(pi0)
     * 2) p+p ->  D  +(pi+)+(pi0)
     * 3) p+p -> p+p +2(pi0)
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS_2_pi - Sum of the pi0 cross sections from the above channels in [mb]
     */
    double sigma_2_pi(double Tp);

    /**
     * Calculate the total inelastic cross section for proton-proton scattering.
     *
     * This function calculates the proton-proton total inelastic cross section
     * based on fitting PDG data, including TOTEM @ LHC.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return XS - Total inelastic cross section in [mb]
     */
    double sigma_inel(double Tp);

    /**
     * Calculate the average pi0 production multiplicity.
     *
     * This function calculates the average pi0 production multiplicity given
     * by Geant4 for Tp <= 100 GeV and SIBYLL for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return multip_pi0 - Average pi0 production multiplicity
     */
    double multip_pi0_SIBYLL(double Tp);
    /**
     * Calculate the average pi0 production multiplicity.
     *
     * This function calculates the average pi0 production multiplicity given
     * by Geant4 for Tp <= 100 GeV and QGSJET for Tp > 100 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return multip_pi0 - Average pi0 production multiplicity
     */
    double multip_pi0_QGSJET(double Tp);
    /**
     * Calculate the average pi0 production multiplicity given by Geant4 for Tp >= 1 GeV.
     *
     * This function calculates the average pi0 production multiplicity given by Geant4.
     * It is valid for Tp >= 1 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return multip_pi0 - Average pi0 production multiplicity
     */
    double multip_pi0_Geant4(double Tp);
    /**
     * Calculate the average pi0 production multiplicity.
     *
     * This function calculates the average pi0 production multiplicity given
     * by Geant4 for Tp <= 50 GeV and Pythia 8 for Tp > 50 GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return multip_pi0 - Average pi0 production multiplicity
     */
    double multip_pi0_Pythia(double Tp);

    /**
     * Calculate the maximum gamma-ray energy allowed by kinematics in the LAB frame.
     *
     * This function calculates the maximum gamma-ray energy allowed by kinematics
     * in the LAB frame. Tp and Eg_max are in GeV.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Eg_max - Maximum gamma-ray energy in [GeV]
     */
    double Egamma_max(double Tp);

    /**
     * Calculate the maximum pi0 energy allowed by kinematics in the LAB frame.
     *
     * This function calculates the maximum pi0 energy allowed by kinematics
     * in the LAB frame.
     *
     * @param Tp - Proton kinetic energy in the LAB frame in [GeV]
     * @return Epi_maxLAB - Maximum pi0 energy in [GeV]
     */
    double E_pi_max_LAB(double Tp);



};
#endif