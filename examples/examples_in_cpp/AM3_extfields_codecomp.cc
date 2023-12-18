#include "AM3/consts.h"
#include "AM3/core.h"
#include "AM3/kernels.h"
#include "AM3/util.h"
#include <cmath>
#include <iostream>

const double k_B =8.6e-5; 
const double h = 4.1e-15; 
const double m_e = 9.10939 *pow(10, -28);  

using std::cout;
using std::endl;

double PlanckDistributionGamma(double Gamma, double Temperature){
    double res =0; 
    double Energy = Gamma* masse; 
    double lgr= Energy/(k_B*Temperature); 
    double fac = 8.0 *mathpi/pow((c0*h), 3) ; 
    double expo= exp(lgr)-1; 
    if(lgr>1e-9 && lgr<1e10) {
  	res = Gamma*Gamma*Gamma/expo*fac;} 
    return res; }

int main()
{
	// TimeStart

	// ======== Create RunParameters object ========

	double Radius = 1.e15; 
	RunParams rp(
		Radius // comoving radius of the blob
	);

	
	rp.Pjet = 8.520566180473009e+43;

	double I_ext = 8.1e-6; 
	double Temperature = 1.e6; 

	double Thermal_luminosity = I_ext * 4 * mathpi* Radius * m_e * pow(c0, 3)/ sigmaT; 

	// allocates the power of electrons and protons at injection in the comoving frame.
	// i.e. electron_template_injection_luminosity = 0.1 sets the injection power to be 0.1 * Pjet.
	rp.electron_template_injection_luminosity = 0.0;
	rp.proton_template_injection_luminosity = 1.0;


	// spectral indices of the lower and higher part of the broken power-law injection function.
	// i.e, e_inj_idx_H = 1.6 sets E*dN/dE spectral index to be E^-1.6 and dN/dE index to be E^-2.6
	rp.electron_template_injection_emin = (int) 0;
	rp.electron_template_injection_emax = (int) 92.;
	rp.electron_template_injection_index = 1.9 -1.0; 


	// minimum injection energy of protons.
	rp.PRO_inj_min = 1.0;
	rp.PRO_inj_max = 184.52;

	rp.PRO_inj_index = 1.9 - 1.0; 
	// resulting in Ep_max = exp ( 12.6 ) GeV

	// set time step: as a fraction of dynamical timescale.
	rp.FRACt = 0.001; 
	rp.FRACa = 1.e20; 
	
	//Initialize data structures
	AM3Arrays* dat = new AM3Arrays();
		
	// //Initialize all physics objects
	PhysicsHandler ph(rp, *dat);
	// cout << "Hi!" << endl;

	// // magnetic field value. i.e. oSyn.Update_Mag_Field( 0.1 ) sets the comoving magnetic field to be 0.1 Gauss
	ph.oSyn.Update_Mag_Field(10.0);
	

	SimulationManager sim(rp, ph);

	// // for "ac=acceleration" : 1 = no acceleration
	// // for "in=injection": 1 = mono injection ; 2 = powerlaw inj, 3= broken power law
	// // for "es=escape": es 1 = simple escape ; es 2 = full consideration
	// // for others : 1 = on, 0 = off
	
	// ======== Set interaction types and compute the integration kernels ========

	sim.process_ac = 1;
	sim.process_template_powerlaw_injection = 2;
	sim.process_ic = 0;
	sim.process_sy = 0;
	sim.process_pp = 0;
	sim.process_bethe_heitler = 0;
	sim.process_photopion = 1;
	sim.process_escape = 1;
	sim.process_ad = 0; 
	sim.process_annihilation_emission = 0; 
	sim.process_ic_cooling = 0; // switch for A & B terms 
	sim.process_syn_cooling = 0; 
	sim.estimate_max_energies = 0; 
	sim.process_extern_pi = 0;

	sim.solver_algorithm = 1; 

	sim.process_proton_compton= 0; 
	sim.process_proton_syn = 0; 
	sim.process_proton_syn_cooling = 0; 

	sim.ReinitializeSolverAlgorithms(); 
	// toy function to specify pions computed from other codes (NEUCOS)

	KER_Init(sim, ph);

	cout << "Kernel calculation returned" << endl;
	sim.Clear_Particle();

	// // ======== simulation ========


	double ext_gamma[BIN_X]={0.};
	double ext_integr=0;

	for(int i=0;i<BIN_X;i++) {
		double Gamma=exp((XI+i)*D_X);
		double planck=PlanckDistributionGamma(Gamma, Temperature);
		if(planck<1e-100){planck=0.;}
		ext_gamma[i]=planck;

		if(i>0){
			double Gamma0 = exp((XI+i-1)*D_X);
			ext_integr+=(ext_gamma[i]+ext_gamma[i-1])*0.5*(Gamma-Gamma0); // integrate with trapz rule
		}
	}


	double norm = I_ext/ext_integr * 3. *c0 / (sigmaT * pow(Radius, 2))  * Rate_SSC_CGS; 

	for(int i=0;i<BIN_X;i++) {
		ext_gamma[i] *= norm; }

	sim.External_Phot(ext_gamma); 

	cout << "Starting evolution" << endl;
	for (int i = 0; i < 1000; i++)
		sim.EVO();

	// // ======== output ========

	/*double NUT[BIN_P]; // to collect total neutrino flux

	for (int i = 0; i < BIN_P; i++)
		NUT[i] = dat->NUm[i] + dat->NUe[i] + dat->NUmA[i] + dat->NUeA[i];*/

	array_to_file("gma", dat->LepG, 0, 0, 0, BIN_X);
	array_to_file("ele", dat->LepE, 0, 0, 0, BIN_E);


	delete dat;
	return 0;
}
