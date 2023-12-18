#include "AM3/consts.h"
#include "AM3/core.h"
#include "AM3/kernels.h"
#include "AM3/util.h"
#include <cmath>
#include <iostream>


using std::cout;
using std::endl;

int main()
{
	// TimeStart

	// ======== Create RunParameters object ========

	RunParams rp(
		1.0e15 // comoving radius of the blob
	);

	double I_inj = -4.48 ; 
	
	rp.Pjet = pow(10.0, I_inj) * 4.0 * mathpi * 1.0e15 * 9.0 *pow(10.0, -28) * pow(c0,3.0) / sigmaT;

	// allocates the power of electrons and protons at injection in the comoving frame.
	// i.e. electron_template_injection_luminosity = 0.1 sets the injection power to be 0.1 * Pjet.
	rp.electron_template_injection_luminosity = 1.0;
	rp.proton_template_injection_luminosity = 0.0;


	// spectral indices of the lower and higher part of the broken power-law injection function.
	// i.e, e_inj_idx_H = 1.6 sets E*dN/dE spectral index to be E^-1.6 and dN/dE index to be E^-2.6
	rp.electron_template_injection_emin = (int) 0;
	rp.electron_template_injection_emax = (int) 92.;
	rp.electron_template_injection_index = 1.9 -1.0; 


	// minimum injection energy of protons.
	rp.PRO_inj_min = 1.0;

	// resulting in Ep_max = exp ( 12.6 ) GeV
	rp.PRO_inj_max = 126.0;

	// set time step: as a fraction of dynamical timescale.
	rp.FRACt = 0.001; 
	
	//Initialize data structures
	AM3Arrays* dat = new AM3Arrays();
		
	// //Initialize all physics objects
	PhysicsHandler ph(rp, *dat);
	// cout << "Hi!" << endl;

	// // magnetic field value. i.e. oSyn.Update_Mag_Field( 0.1 ) sets the comoving magnetic field to be 0.1 Gauss
	ph.oSyn.Update_Mag_Field(50.0);
	

	SimulationManager sim(rp, ph);

	// // for "ac=acceleration" : 1 = no acceleration
	// // for "in=injection": 1 = mono injection ; 2 = powerlaw inj, 3= broken power law
	// // for "es=escape": es 1 = simple escape ; es 2 = full consideration
	// // for others : 1 = on, 0 = off
	
	// ======== Set interaction types and compute the integration kernels ========

	sim.process_ac = 1;
	sim.process_template_powerlaw_injection = 2;
	sim.process_ic = 1;
	sim.process_sy = 1;
	sim.process_pp = 1;
	sim.process_bethe_heitler = 0;
	sim.process_photopion = 0;
	sim.process_escape = 1;
	sim.process_annihilation_emission = 1; 
	sim.process_ic_cooling = 0; // switch for A & B terms 
	sim.process_syn_cooling = 1; 
	sim.estimate_max_energies = 0; 
	sim.process_extern_pi = 1;

	// toy function to specify pions computed from other codes (NEUCOS):


	/* for(int i=0; i<BIN_P; i++){
		dat->Q_pi_0[i] = 0.01/exp(i);
		dat->Q_pi_p[i] = 0.02/exp(i);
		dat->Q_pi_m[i] = 0.05/exp(i);
	} */

	KER_Init(sim, ph);

	cout << "Kernel calculation returned" << endl;

	// // ======== simulation ========

	sim.Clear_Particle();

	cout << "Starting evolution" << endl;
	for (int i = 0; i < 10000; i++)
		sim.EVO();

	// // ======== output ========

	/*double NUT[BIN_P]; // to collect total neutrino flux

	for (int i = 0; i < BIN_P; i++)
		NUT[i] = dat->NUm[i] + dat->NUe[i] + dat->NUmA[i] + dat->NUeA[i];*/

	array_to_file("gma", dat->LepG, 0, 0, 0, BIN_X);
	array_to_file("ele", dat->LepE, 0, 0, 0, BIN_E);
	//array_to_file("nu", NUT, 0, 0, 0, BIN_P);
	//sim.WriteQppToFile(0,0,0); // XR: commented out until implemented in library (19.10.03)

	// // For the names of the particle arrays, their units and the functions above, see the header file "AM3_declarations.h".
	// // Lengths of array: LepG: BIN_X;   LepE,LepP : BIN_E;    HadP, HadN, NUe, NUeA, NUm, NUmA : BIN_P

	// TimeOver
	//sim.WriteQppToFile(0,0,0); 
	// 	return 0;

	delete dat;
	return 0;
}
