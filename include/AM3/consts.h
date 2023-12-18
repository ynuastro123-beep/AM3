/**
 * @file consts.h
 * @date 2023-04-04
 * Physics & math constants
 * 
 * SSC units (L = sqrt(sigma_T), E = m_e, v = c) are used for lengths, times, and rates
 * Include math.h after all constants are defined.
 */
//======== Physics, Math Constants ========

const double
    mathpi = 3.141592654, //!<  math PI
    lambdaC_over_8pi = 11.8332, //<! SSC units (L=sqrt(sigma_Thomson,E=masse,v=c)
    L_SSC_CGS = 8.156e-13, //<! = sigma_T^(1/2)
    T_SSC_CGS = 2.719e-23, //<! = L/c = sigma_T^(1/2) / c
    n_SSC_CGS = 1.843e36,  // = L^-3 = sigma_T^(-3/2)
    Rate_SSC_CGS = 6.784e58, // = L^-3 / T = c/sigma_T^2
    erg_GeV = 624.0, //!< conversion of erg to GeV 
    statcol = 4.803e-10, // elementary charge in statc
    sigmaT = 0.665e-24,  //!< Thomson cross section [cm^2]
    massp = 0.938, // proton mass / GeV
    massn = 0.938, // neutron mass / GeV
    masspi0 = 0.1350, 
    masspip = 0.1396,
    masspim = 0.1396,
    masseta = 0.54786,
    massmu = 0.10566,
    masse = 0.511e-3, //GeV
    tdec_pipm = 2.6033e-8, // sec
    c0 = 3.0e10,      // speed of light cgs
    mubarn = 1.0e-30, //cm^-2, c0 and densities should be consistent with this. microbarn
    mrp2e = massp / masse; //!< ratio between proton and electron masses

/*This is not a good design but due to bugs with Apple OX,
we have to define these on a global level */
