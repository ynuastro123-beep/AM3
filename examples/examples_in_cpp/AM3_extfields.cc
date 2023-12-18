#include "AM3/core.h"
#include "AM3/kernels.h"
#include "AM3/util.h"	
#include "AM3/consts.h"

#include <cmath>
#include <cstdio>
#include <iostream>


using std::cout;
using std::endl;
using namespace std;

static double redshift=.3; // Source redshift
static double lorentz=22.; // Lorentz factor of the blob
static const double dt_radius=1.94e18; // Torus radius [cm]. Barnacka et al 2013
static const double disk_luminosity=5e45; // Torus luminosity in the BH frame[erg/s] assuming a DT covering factor of 0.2.
										// Based on Nalewajko et al 2012, Barnacka et al 2013
static double r_diss=1e18; // Dissipation radius [cm] (default value)
static double f_cov=0.1; // Dissipation radius [cm] (default value)

static int PRINT_SED=0; // whether or not to print the sed to a file in the lustre


// Thermal Distribution (unnormalized)
//
// return: E^2dN/dE [a.u.]
// par x: log10[E (GeV)]
// par temperature [K]
double PlanckDistribution(double en, double temperature) {
  double res =0;
  double lgr=en/(8.6e-14*temperature);
  double expo=exp(lgr)-1;
  if(lgr>1e-9 && lgr<1e10) {
  	res = en*en*en/expo;
  }
  return res;
}



// Scaling of density of external photon field with dissipatino radius
// Barnacka 2013
//
//return: scaling factor <=1
//par r: dissipation radius
//par r0: radius of the external emitting region
//par ext: exponent (3 for BLR, 4 for DT)
double PhotonDensityScaling(double r, double r0, double ext){
  double fact = pow(r/r0, ext);
  return 1./(1+fact);
}

// Main function where the flare is simulated.
//
// return: SED (dL/dE) in the observer's frame [s^-1]
// par n_pars: number of parameters passed in pars
// par pars: list of values to replace the default parameter values  
int main(){

	// ======== Create RunParameters object ========

	RunParams rp(
		1.0e17 // comoving radius of the blob
	);

		// Rblob = ;
	
	rp.Pjet = pow(10.0, 42.4);

	// allocates the power of electrons and protons at injection in the comoving frame.
	// i.e. electron_template_injection_luminosity = 0.1 sets the injection power to be 0.1 * Pjet.
	rp.electron_template_injection_luminosity = 0.1;
	rp.proton_template_injection_luminosity = pow(10.0, 5.5);



	// minimum, break, maximum E of injecting primary electrons. i.e. here E_break = exp(8.8) m_e c^2
	rp.electron_template_injection_emin = 10;
	rp.electron_template_injection_emax = 120;
	rp.electron_template_injection_index = 1.2;

	// minimum injection energy of protons.
	rp.PRO_inj_index = 1.0;

	// resulting in Ep_max = exp ( 12.6 ) GeV
	rp.PRO_inj_max = 126.0;

	// set time step: as a fraction of dynamical timescale.
	rp.FRACt = 0.01; 
	
	//Initialize data structures
	AM3Arrays* dat = new AM3Arrays();
		
	// //Initialize all physics objects
	PhysicsHandler ph(rp, *dat);
	// cout << "Hi!" << endl;

	// // magnetic field value. i.e. oSyn.Update_Mag_Field( 0.1 ) sets the comoving magnetic field to be 0.1 Gauss
	ph.oSyn.Update_Mag_Field(pow(10.0, -1.95));
	

	SimulationManager sim(rp, ph);

	// // for "ac=acceleration" : 1 = no acceleration
	// // for "in=injection": 1 = mono injection ; 2 = powerlaw inj, 3= broken power law;
	// // for "es=escape": es 1 = simple escape ; es 2 = full consideration
	// // for others : 1 = on, 0 = off
	
	// ======== Set interaction types and compute the integration kernels ========

	sim.process_ac = 1;
    sim.process_template_powerlaw_injection = 2;
    sim.process_ic = 1;
    sim.process_sy = 1;
    sim.process_pp = 1;
    sim.process_bethe_heitler = 1;
    sim.process_photopion = 1;
    sim.process_escape = 1;

	KER_Init(sim, ph);

	cout << "Kernel calculation returned" << endl;



    // ======== Input external photon fields ========

	double ext_gamma[BIN_X]={0.};
	double ext_integr=0;

	for(int i=0;i<BIN_X;i++) {
		double E=exp((XI+i)*D_X)*masse;
		double planck=PlanckDistribution (E/lorentz,500.)/E;
		if(planck<1e-100){planck=0.;}
		ext_gamma[i]=planck;

		if(i>0){
			double E0 = exp((XI+i-1)*D_X)*masse;
			ext_integr+=(ext_gamma[i]+ext_gamma[i-1])*0.5*(E-E0); // integrate with trapz rule
		}
	}
	// Normalize to thermal luminosity
	double thermal_luminosity = disk_luminosity*f_cov; // erg/s
	for(int i=0;i<BIN_X;i++) {
		double norm=0;
		if(ext_integr>0){
			norm=thermal_luminosity/ext_integr;
		}
		ext_gamma[i]*=norm/(4./3*M_PI*pow(dt_radius,3.))*pow(sigmaT,2.)/3e10*624.15*lorentz*lorentz;
	}

    // ======== Simulation ========

	sim.Clear_Particle();

	cout << "Starting evolution" << endl;
	for (int i = 0; i < 200; i++){
		for (int j= 0; j<BIN_X; j++){
			cout << dat->LepE[j]<<' '; 
		}
		cout<<'\n'; 
		sim.EVO(ext_gamma); // Evolve time-step while injectiong external photon field
	}

	// // ======== output ========

	double NUT[BIN_P], PN[BIN_P]; // to collect total neutrino flux

	for (int i = 0; i < BIN_P; i++){
		NUT[i] = dat->NUm[i] + dat->NUe[i] + dat->NUmA[i] + dat->NUeA[i];
		PN[i] = dat->HadN[i] + dat->HadP[i]; 
	}

	array_to_file("gma", dat->LepG, 0, 0, 0, BIN_X);
	array_to_file("ele", dat->LepE, 0, 0, 0, BIN_E);
	array_to_file("nu", NUT, 0, 0, 0, BIN_P);
	// // For the names of the particle arrays, their units and the functions above, see the header file "AM3_declarations.h".
	// // Lengths of array: LepG: BIN_X;   LepE,LepP : BIN_E;    HadP, HadN, NUe, NUeA, NUm, NUmA : BIN_P

	// TimeOver

	// 	return 0;


    // ======== Output ========


	// Create array with SED in the observer's frame for return
	
	double y_arr_gamma[BIN_X]={0.}; 

	double vol_blob = rp.Rblob*rp.Rblob*rp.Rblob*4.0*M_PI/3.0;
	double tvar = rp.Rblob/c0;
	printf("\n\n\n\nR_blob: %.2e Vol: %.2e t_var: %.2e\n\n\n\n", rp.Rblob, vol_blob, tvar);
	
	for(int i=0; i<BIN_X; i++){
		y_arr_gamma[i]=dat->LepG[i]*vol_blob/tvar*pow(sigmaT,-1.5); // convert EdN/dE into dL/dE [s^-1]
		y_arr_gamma[i]*=pow(lorentz,3.)/pow(redshift,2.); // Boost luminosity spectrum into observer's frame
	}


	// Pass SED to numpy array for return

	//TimeOver

	if(PRINT_SED){
		char sed_filename[100];
		char *d=sed_filename;
		d+=sprintf(d, "/home/anni/Work/AM3/");
		char *lustre_dir=d;

		d+=sprintf(d,"180712sed");
		d+=sprintf(d, "_%.4f_%.4f_%.4f_%.4f_%.4f_%.4f", rp.b_Gauss, log10(rp.Rblob), log10(rp.electron_template_injection_luminosity), log10(rp.proton_template_injection_luminosity), lorentz, rp.PRO_inj_max);
		d+=sprintf(d,".dat");
		printf("Output to %s.\n", lustre_dir);

		FILE *sed_file = fopen (sed_filename, "a");
		for (int k=0;k<BIN_X;k++){
			fprintf(sed_file, "%.2e\n", y_arr_gamma[k]);
		}
		fclose(sed_file);
	}
	

	delete dat;
	return 0;
}

