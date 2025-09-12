/**
 * @file solver.h
 * 
 * @date 2023-04-17
 * 
 */
#ifndef SOLVER_H
#define SOLVER_H

#include "gsl/gsl_linalg.h"
#include "gsl/gsl_spline.h"

#include <cmath>
#include <iostream>
#include <fstream>
#include <string>
#include <algorithm>
#include <vector>
#include <stdexcept>

/**
 * @class SolverAlgorithm
 * @brief Class containing the solver for particle evolution.
 * 
 * This class contains methods and data members for solving the evolution of all
 * particles for one time step. It converts the units and takes the precalculated 
 * values of the coefficients for each step. It provides several solver algorithms
 * for different regimes and can handle both numerical and semi-analytical methods.
 */
class SolverAlgorithm
{
    public:
        /**
         * @brief Constructor for the SolverAlgorithm class.
         * 
         * example UNIT: in code t=5 corresponds to physical t = 5 * T_UNIT_S seconds.
         * 
         * @param p_name Particle name.
         * @param NB Number of bins.
         * @param PGO Photon grid origin.
         * @param DX Logarithmic energy grid step size (dlnE).
         * @param XUG Energy unit in GeV.
         * @param LUC Length unit in cm.
         * @param TUS Time unit in seconds.
         * @param HLS Half-life in seconds.
         * @param MR Mass ratio compared to electron mass.
         * @param Dt Time step in units of the TUS parameter.
         * @param process_sy Flag indicating whether to calculate synchrotron cooling.
         * @param process_quantum_syn_cooling Flag indicating whether to include synchrotron cooling in the quantum regime.
         * @param process_ic Flag indicating whether to calculate inverse Compton cooling.
         * @param process_decay Flag indicating whether to calculate particle decay.
         * @param threshold_cool_dom Threshold for cooling dominance.
         * @param threshold_esc_dom Threshold for sink dominance.
         * @param threshold_matrix Threshold for matrix/analytic solver.
         * @param simpleqintegration Flag indicating whether to use simple integration in semianalytic treatment.
         * @param verbose Verbosity flag.
         */
        SolverAlgorithm(
            std::string p_name, int NB, int PGO, double DX,
            double XUG, double LUC, double TUS,
            double HLS, double MR, double Dt,
            bool process_sy, bool process_quantum_syn_cooling, 
            bool process_ic, bool process_decay,
            double threshold_cool_dom, double threshold_esc_dom,
            double threshold_matrix, bool simpleqintegration, bool verbose);
        /**
         * @brief Destructor for the SolverAlgorithm class.
         */
        ~SolverAlgorithm();


        const std::string particle_name; //!< particle name

        const int N_BINS; //!< number of energy grid points
        const int PHOT_GRID_ORIGIN;  //!< photon grid origin

        const double DELTA_X; //!< dlnE of energy grid
        const double X_UNIT_GEV; //!< Energy unit in GeV.
        const double L_UNIT_CM; //!< Length unit in cm.
        const double T_UNIT_S; //!< Time unit in seconds.
        const double HALF_LIFE_S; //!< Half-life in seconds.
        const double MASS_R; //!< Mass ratio compared to electron mass.
        double delta_t; //!< Time step in units of TUS.
        int step_counter; //!< step counter

        const bool process_sy; //!< Flag indicating whether to calculate synchrotron cooling.
        const bool process_quantum_syn_cooling; //!< Flag indicating whether to include synchrotron cooling in the quantum regime.
        const bool process_ic; //!< Flag indicating whether to calculate inverse Compton cooling.
        const bool process_decay; //!< Flag indicating whether to calculate particle decay.
        
        double threshold_cool_dom; //!< Threshold for cooling dominance.
        double threshold_esc_dom; //!< Threshold for sink dominance.
        double threshold_matrix; //!< Threshold for matrix/analytic solver.
        bool simpleqintegration; //!< Flag indicating whether to use simple integration in semianalytic treatment.
        bool verbose; //!< Verbosity flag.

        /**
         * @brief Update the time step for the solver.
         * 
         * @param dt_sec Time step in seconds.
         */
        void updateDeltaT(double dt_sec);
        
        
        /**
         * @brief Evolve the solver by one time step.
         * 
         * evolve: checks if needs to be evolved, then call solve_next_step afterwards
         * 
         * @param b_gauss Magnetic field in Gauss.
         * @param n_phot Current target photon spectrum.
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param current_spectrum Current spectrum.
         * 
         * @returns density at next step
         */
        std::vector<double> evolve(
            double b_gauss, const std::vector<double> &n_phot,
            std::vector<double> a_esc, std::vector<double> A_cool,
            const std::vector<double> &q_inj,
            const std::vector<double> &current_spectrum);

        /**
         * @brief Adds synchrotron and inverse Compton cooling to total A_cool.
         * 
         * checks if kernels are calculated and calculates A_syn and A_ic
         * 
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param b_gauss Magnetic field in Gauss.
         * @param n_phot Current target photon spectrum.
         */
        void add_syn_ic(
            std::vector<double> &A_cool, double b_gauss,
            const std::vector<double> &n_phot);

        double
            *alpha_decay, //< = sink rate, dN/dt|decay = -alpha_decay * N, alpha_decay>0
            *Asy,         //< Asy = dE/dt/E due to synchrotron loss, Asy<0
            *Aic;         //< Aic = dE/dt/E due to inverse Compton loss, Aic<0

        
        int ker_status;//< After calling compute_ic_ker(), ker_status changes value to 1
        double **ker_ic;//< E_particle_GeV, E_ph_GeV; [N_BINS][N_BINS-PHOT_GRID_ORIGIN]
        void compute_ic_ker(); //< fill the 2d array ker_ic[][]

        /**
         * @brief function to compute ker_ic[][].
         * 
         * cf. eq. A19 of Klinger et al. 2023 taken from
         * Jones, "Inverse Compton Scattering of Cosmic-Ray Electrons", P.R. 1965, Eqn. 13-15
         *
         * @param gamma Energy of incoming particle 
         * @param Eph_GeV Energy of incoming photon 
         */
        double Fic(double gamma, double Eph_GeV);
        // utility functions to construct Fic
        double Fic_1(double z); //< utility functions to construct Fic
        double Fic_2(double z); //< utility functions to construct Fic
        double polylog(double z); // utility functions to construct Fic, valid for -inf<z<1.0
        double polylog_smallz(double z); //< utility functions to calc polylog
        double polylog_rk4(double z); //< utility functions to construct polylog
        double polylog_largez(double z); //< utility functions to construct polylog

        // solve next step using corresponding solver for each regime
        /**
         * @brief Solve next step using corresponding solver for each regime.
         * 
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param n0 Current spectrum.
         */
        std::vector<double> solve_next_step(
            const std::vector<double> &a_esc, const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0);

        /**
         * @brief Solve using steady state approx for a term.
         * 
         * Cf. eq. B75 of Klinger et al. 2023
         * 
         * @param a_esc Sum of all sink terms.
         * @param q_inj Sum of all source terms.
         * @param n0 Current spectrum.
         */
        std::vector<double> solve_steadystate_esc_inj(
            const std::vector<double> &a_esc,
            const std::vector<double> &q_inj, const std::vector<double> &n0);

        /**
         * @brief Solve using steady state approx including A and a term.
         * 
         * Cf. eq. B76 of Klinger et al. 2023
         * 
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param n0 Current spectrum.
         * @param i0 First index to determine min. energy of grid.
         */
        std::vector<double> solve_steadystate_esc_cool_inj(
            const std::vector<double> &a_esc, const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0,
            const int i0);

        /**
         * @brief Solve using steady state approx including A term.
         * 
         * Cf. eq. B78 of Klinger et al. 2023
         * 
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param n0 Current spectrum.
         * @param i0 First index to determine min. energy of grid.
         */
        std::vector<double> solve_steadystate_cool_inj(
            const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0,
            const int i0);

        /**
         * @brief Solve using matrix solver including A and alpha term.
         * 
         * Cf. eq. B80 of Klinger et al. 2023
         * 
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param n0 Current spectrum.
         */
        std::vector<double> solve_matrix(
            const std::vector<double> &a_esc, const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0);





        // ******** matrix method ********
        
        /**
         * @brief Constructs the matrix for the tridiagonal matrix solver.
         * 
         * Writes into the arrays given below as references.
         * 
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param DiffAL Diagonal elements.
         * @param DiffBL Diagonal elements.
         * @param DiffDL Diagonal elements.
         * @param PerLeftE Diagonal elements.
         * @param PerDiagE Diagonal elements.
         * @param PerRightE Diagonal elements.
         * @param TriSuperE Diagonal elements.
         * @param TriSubE Diagonal elements.
         * @param TriQE Source term in matrix equation.
         * @param TempNVE Diagonal elements.
         */
        void construct_trid_mat(
            const std::vector<double> a_esc, const std::vector<double> &A_cool,
            const std::vector<double> &q_inj,
            double *DiffAL, double *DiffBL, double *DiffDL,
            double *PerLeftE, double *PerDiagE, double *PerRightE,
            double *TriSuperE, double *TriDiagE, double *TriSubE,
            double *TriQE, double *TempNVE);

        
        /**
         * @brief Weights A for the tridiagonal matrix solver.
         * 
         * Calculates the A from the Chang&Cooper scheme
         * 
         * @param i index on E-grid.
         * @param j number of iteration.
         * @param p A_+.
         * @param q B_+.
         * @param A_total Sum of all cooling(/advection) terms.
         */
        double A(int, int, double, double, const std::vector<double> &A_total);

        /**
         * @brief Calculates the delta from the Chang&Cooper scheme.
         * 
         * @param k number of iteration.
         * @param p A_+.
         * @param q B_+.
         */
        double chc_delta(int k, double p, double q);

        /**
         * @brief Calculates matrix product with vector (optimized for tridiagonal matrix).
         * 
         * @param Res Result vector.
         * @param DiagL Tridigonal matrix diagonal.
         * @param Diag Tridigonal matrix diagonal.
         * @param DiagR Tridigonal matrix diagonal.
         * @param Vec Input vector.
         * @param size size of vector.
         */
        void MatOP_TriDiagMDotV(
            double *, double *, double *, double *, const double *, int);
        /**
         * @brief Solve tridiag matrix system.
         * 
         * @param TriDiagE Tridigonal matrix diagonal.
         * @param TriSuperE above (super) diagonal.
         * @param TriSubE below (sub) diagonal.
         * @param TempNVE Term on the other side (b).
         * @param result Result vector.
         * @param size size of vector.
         */
        void Solve_TriDiagMat(double *, double *, double *, double *, double *, int);

        // ******** semi-analytical method ********

        /**
         * @brief Compute max. cooled energy = upper boundary in intergral.
         * 
         * compute and fill b_lin, obtain spline-fit gsl_spl_fn_ivB, 
         * compute y(x) at each x=xi
         * Cf. eq. B77 of Klinger et al. 2023 (Equation 105 in Gao et al 2016)
         * 
         * 
         * @param N Tridigonal matrix diagonal.
         * @param x_ln above (super) diagonal.
         * @param y_ln below (sub) diagonal.
         * @param gsl_spl_fn_ivB Spline interpolation of inverse B.
         * @param gsl_spl_ac_ivB Spline interpolation of inverse B.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         */
        void compute_y(
            int, double *, double *,
            gsl_spline *, gsl_interp_accel *, gsl_spline *, gsl_interp_accel *);

        /**
         * @brief Evaluate integral.
         * 
         * B(x):= -intg_{0}^{x}ivA(x')dx'
         * 
         * @param lower integration x boundaries, x = lnE
         * @param upper integration x boundaries, x = lnE
         * @param N_INTG number of integration points.
         * @param x_min interpolation x boundaries, x = lnE.
         * @param x_max interpolation x boundaries, x = lnE.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         */
        double rk4_gslspl_b(
            double lower, double upper, const int N_INTG, double x_min, double x_max,
            gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA);

        /**
         * @brief Evolve seminanalytical.
         * 
         * Cf. eq. B76 of Klinger et al. 2023 (Equation 104 in Gao et al 2016)
         * 
         * @param n1 Result vector.
         * @param N Number of energy grid points.
         * @param x_ln Log energy grid.
         * @param y_ln Log y from compute_y.
         * @param a_esc Sum of all sink terms.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_fn_n Spline interpolation of n.
         * @param gsl_spl_ac_n Spline interpolation of n.
         * @param gsl_spl_fn_lna Spline interpolation of log a.
         * @param gsl_spl_ac_lna Spline interpolation of log a.
         * @param gsl_spl_fn_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_ac_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_fn_q2_intg Spline interpolation of q2_intg.
         * @param gsl_spl_ac_q2_intg Spline interpolation of q2_intg.
         * @param gsl_spl_fn_q3_intg Spline interpolation of q3_intg.
         * @param gsl_spl_ac_q3_intg Spline interpolation of q3_intg.
         * @param q1_q2_sep index where to switch between regime 1 and 2.
         * @param q2_q3_sep index where to switch between regime 2 and 3.
         */
        void compute_n1_a_A(
            std::vector<double> &n1, int N, double *x_ln, double *y_ln,
            const std::vector<double> &a_esc, const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0,
            gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA,
            gsl_spline *gsl_spl_fn_n, gsl_interp_accel *gsl_spl_ac_n,
            gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna,
            gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
            gsl_spline *gsl_spl_fn_q_intg, gsl_interp_accel *gsl_spl_ac_q_intg,
            gsl_spline *gsl_spl_fn_q2_intg, gsl_interp_accel *gsl_spl_ac_q2_intg,
            gsl_spline *gsl_spl_fn_q3_intg, gsl_interp_accel *gsl_spl_ac_q3_intg,
            int q1_q2_sep, int q2_q3_sep);

        /**
         * @brief Evolve seminanalytical with alpha = 0.
         * 
         * Cf. eq. B78 of Klinger et al. 2023 (Equation 104 in Gao et al 2016)
         * 
         * @param n1 Result vector.
         * @param N Number of energy grid points.
         * @param x_ln Log energy grid.
         * @param y_ln Log y from compute_y.
         * @param A_cool Sum of all cooling(/advection) terms.
         * @param q_inj Sum of all source terms.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_fn_n Spline interpolation of n.
         * @param gsl_spl_ac_n Spline interpolation of n.
         * @param gsl_spl_fn_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_ac_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_fn_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_ac_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_fn_q2_intg Spline interpolation of q2_intg.
         * @param gsl_spl_ac_q2_intg Spline interpolation of q2_intg.
         * @param gsl_spl_fn_q3_intg Spline interpolation of q3_intg.
         * @param gsl_spl_ac_q3_intg Spline interpolation of q3_intg.
         * @param q1_q2_sep index where to switch between regime 1 and 2.
         * @param q2_q3_sep index where to switch between regime 2 and 3.
         */
        void compute_n1_A(
            std::vector<double> &n1, int N, double *x_ln, double *y_ln,
            const std::vector<double> &A_cool,
            const std::vector<double> &q_inj, const std::vector<double> &n0,
            gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA,
            gsl_spline *gsl_spl_fn_n, gsl_interp_accel *gsl_spl_ac_n,
            gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
            gsl_spline *gsl_spl_fn_q_intg, gsl_interp_accel *gsl_spl_ac_q_intg,
            gsl_spline *gsl_spl_fn_q2_intg, gsl_interp_accel *gsl_spl_ac_q2_intg,
            gsl_spline *gsl_spl_fn_q3_intg, gsl_interp_accel *gsl_spl_ac_q3_intg,
            int q1_q2_sep, int q2_q3_sep);
 
        /**
         * @brief Definite integral of the alpha * ivA array (not exponential of it).
         * 
         * Exponent of Green's function
         * 
         * @param lower integration x boundaries, x = lnE
         * @param upper integration x boundaries, x = lnE
         * @param N_INTG number of integration points.
         * @param x_min interpolation x boundaries, x = lnE.
         * @param x_max interpolation x boundaries, x = lnE.
         * @param gsl_spl_fn_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_ac_lna Spline interpolation of log a (exponent).
         */
        double rk4_gslspl_a(
            double lower, double upper, const int N_INTG, double x_min, double x_max,
            gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna);

        /**
         * @brief Definition of the integrated source*Greens-function term, including the minus sign
         * 
         * Second term of eq. B76 of Klinger et al. 2023 (Equation 104 in Gao et al 2016)
         * 
         * @param lower integration x boundaries, x = lnE
         * @param upper integration x boundaries, x = lnE
         * @param N_INTG_OUTER_PER_BIN number of integration points.
         * @param x_min interpolation x boundaries, x = lnE.
         * @param x_max interpolation x boundaries, x = lnE.
         * @param gsl_spl_fn_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_ac_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_fn_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_ac_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         */
        double rk4_gslspl_q(
            double lower, double upper, const int N_INTG_OUTER_PER_BIN, 
            double *x_ln, double x_min, double x_max,
            gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna,
            gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
            gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA);

        // Definition of the second term, including the minus sign
        /**
         * @brief Simplified definition of the integrated source*Greens-function term, including the minus sign
         * 
         * Second term of eq. B76 of Klinger et al. 2023 (Equation 104 in Gao et al 2016)
         * Simpler method of integration compared to rk4_gslspl_q
         * 
         * @param lower integration x boundaries, x = lnE
         * @param upper integration x boundaries, x = lnE
         * @param N_INTG_OUTER_PER_BIN number of integration points.
         * @param x_min interpolation x boundaries, x = lnE.
         * @param x_max interpolation x boundaries, x = lnE.
         * @param gsl_spl_fn_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_ac_lna Spline interpolation of log a (exponent).
         * @param gsl_spl_fn_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_ac_q_intg Spline interpolation of q_intg.
         * @param gsl_spl_fn_lnmivA Spline interpolation of log - inverse A.
         * @param gsl_spl_ac_lnmivA Spline interpolation of log - inverse A.
         */
        double simple_integral_q(
            double lower, double upper, const int N_INTG_OUTER_PER_BIN, 
            double *x_ln, double x_min, double x_max,
            gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna,
            gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
            gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA);

      // double
      //     *x_ln,  // = x_grid, at i, value = exp(x_ln[i]) * X_UNIT_GEV GeV
      //     *y_ln,  // = solution of equation B(y_ln[i])=B(x_ln[i])+D_t
      //     // *b_lin, // = B(x_ln[i]), b_lin>0

      //     *alpha, // = sink rate, dN/dt|decay+esc = -alpha * N, alpha>0

      //     *Asy,         // Asy = dE/dt/E due to synchrotron loss, Asy<0
      //     *Aic,         // Aic = dE/dt/E due to inverse Compton loss, Aic<0
      //     *Acool,       // Acool = dE/dt/E due to other continuous losses, Acool<0
      //     *ivA,         // ivA = 1/(Asy+Aic), ivA<0
      //     *mivA_ln,     // = ln(-ivA)
      //     *a_ln,        // = ln(-alpha * A^-1)
      //     *q_lin,       // = injection rate array, EdN/dE/dt
      //     *q_intg_lin,  // integrated values over q_lin;
      //     *q2_intg_lin, // integrated values over q_lin, extended array;
      //     *q3_intg_lin; // integrated values over q_lin, extended array;

      // gsl_spline *gsl_spl_fn_lna;     // on (x_ln, a_ln)
      // gsl_spline *gsl_spl_fn_lnmivA;  // on (x_ln, mivA_ln)
      // gsl_spline *gsl_spl_fn_ivB;     // on (x_ln, 1/b_lin)
      // gsl_spline *gsl_spl_fn_q;       // on (x_ln, q_lin)
      // gsl_spline *gsl_spl_fn_q_intg;  // on (x_ln, q_intg_lin)
      // gsl_spline *gsl_spl_fn_q2_intg; // on (x_ln, q2_intg_lin)
      // gsl_spline *gsl_spl_fn_q3_intg; // on (x_ln, q2_intg_lin)
      // gsl_spline *gsl_spl_fn_n;       // on (x_ln, n1_lin)
};

#endif