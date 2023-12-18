/**
 * @file global_defs.h
 * @date 2023-04-13
 * Global parameters for energy grids of leptons, photons, and hadrons
 * Energy consumption: approximately 8 * NBINS_PHO^3 Bytes.
 */

#ifndef GLOBAL_DEFS_H
#define GLOBAL_DEFS_H

// ======================================================
// =========== Adjustable grid parameters ===============
//
// Define length of energy grids and origin of the photon grid.
// See project documentation for details.
//
// Memory consumption : approximately 8 * NBINS_PHO^3 Bytes.
//
// #define NBINS_PHO 620   //!< length of photon spectra, e.g., LepG
// #define XI (-280)  //!< related to the minimum and maximum photon energies: E_min = exp(XI * D_X) m_e c^2, E_max = exp((XI + NBINS_PHO - 1) * D_X) m_e c^2
//
// Example : for an AGN leptonic simulation, NBINS_PHO 500 and XI (-250) may be fine.
// For UHECR simulations, setting NBINS_PHO 620 and XI (-280) will run protons up to 40 ZeV.
// ======================================================


// ======================================================
// ================ Other grid parameters ===============
//
// Width of one bin on an lnE grid.
// WARNING: Different values of grid spacing have NOT been tested, 
// so it is recommended not to change D_X.
// #define D_X 0.1 //!<  Width of one bin on an lnE grid.

// #define BIN_3X (3 * NBINS_PHO) //!< length of working arrays
// #define NBINS_LEP (XI + NBINS_PHO) //!< length of electron (LepE) and positron (LepP) spectra
// #define NBINS_HAD (NBINS_LEP - 26) //!< length of proton (HadP), neutron (HadN), pion, and muon spectra.
// #define XN (-150)  
// #define NBINS_NU (NBINS_HAD - XN) //!< length of neutrino spectra (NUm, NUe, NUeA, NUmA)
// #define BIN_EXT (100)

// #define CRIT_KN 138 //!< related to Klein-Nishina limit, see function calc_ic_phot()
// #define BIN_KN (-XI + CRIT_KN / 2 + 5)

// #define H_XI_L (-76)
// #define H_XI_PH (XI - 76)

// ======================================================
// ====== OpenMP parameter for parallel computing =======
// 
// The number of parallel threads should not exceed 2*N where N is the
// number of cores available. By default, this is conservatively set to 2.
// It can be increased for more efficient calculation of nested loops.
//
#define N_PARALLEL_THREADS 2

#endif
