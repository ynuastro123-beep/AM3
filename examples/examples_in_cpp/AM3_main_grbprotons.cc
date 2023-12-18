#include "AM3/consts.h"
#include "AM3/core.h"
#include "AM3/kernels.h"
#include "AM3/util.h"
#include <cmath>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <chrono>

using std::cout;
using std::endl;



int main()
{

	auto TimeStart = std::chrono::high_resolution_clock::now();

#define AM3_SINGLE_SIM_MUON

#ifdef AM3_SINGLE_SIM_MUON

	bool COMPUTE_KERNAL = 1; // 0: test run without computing kernals; 1: with kernals
	bool EXPORT_RESULT = 1;  // 

	int parameter_set = 3;

	std::string sim_id = std::to_string(parameter_set); // common label for output files.

	// ======== Create RunParameters object ========

	//double Bprime = 10080.204702811432; 
	double Bprime = 56.1901057139942; 
	double Ejet = 4e+49; 

	//RunParams rp(9.e11); 
	RunParams rp(14614322541); 

	/*double imin =79.7766; 
	double imax = 139.6578; */
	double imin =108.8;  
	double imax = 165.6; 
	double imin_p = 22.385797; 
	double imax_p = 214.277; 
	rp.electron_template_injection_emin = int(imin); 
	rp.electron_template_injection_emax = int(imax); 
	rp.electron_template_injection_index = 2.5-1.0 ; 
	rp.PRO_inj_min  = int(imin_p); 
	rp.PRO_inj_max = int(imax_p) ; 
	rp.PRO_inj_index = 2.0 - 1.0; 
	/*
	rp.Vblob = 8.24479576008e+41; 
	rp.Pjet = Ejet /30.; 
	rp.tdynco = 30.; 
	rp.tadiabatic = 30.; */
	rp.Vblob =2.428059537103397e+38; 
	rp.Pjet = 0.0; 
	rp.tdynco =100.; 
	rp.tadiabatic = 100.; 
	//rp.electron_template_injection_luminosity = 1/12. ; 
	rp.electron_template_injection_luminosity = 0.0; 
	//rp.proton_template_injection_luminosity = 10/12.;
	rp.proton_template_injection_luminosity = 0.0;  
	rp.FRACt = 0.001; 
	rp.b_Gauss = Bprime; 


	rp.cutoff_steepness = 1.0; 

	double InitialElectrons[BIN_E]={0.};
	double Co = 3.287610860098452e-25; 

    for (int i = rp.electron_template_injection_emin; i < BIN_E ; i++){
        InitialElectrons[i] = Co * exp((-rp.electron_template_injection_index) * i * D_X) * exp(-exp(0.1*(i - rp.electron_template_injection_emax)));
    } 


	AM3Arrays* dat = new AM3Arrays();
		
	PhysicsHandler ph(rp, *dat);

	ph.oSyn.Update_Mag_Field(rp.b_Gauss);

	SimulationManager sim(rp, ph);

	
	// ======== Set interaction types and compute the integration kernels ========

	sim.process_ac = 1; 
	sim.process_template_powerlaw_injection = 2; 
	/*sim.process_ic = 1; 
	sim.process_sy = 1; 
	sim.process_proton_syn = 1; 
	sim.process_proton_compton = 1; 
	sim.process_pp = 1;  
	sim.process_bethe_heitler = 1; 
	sim.process_photopion = 1; 
	sim.process_escape = 0 ; 
	sim.process_ad = 1; 
	sim.process_annihilation_emission = 1; 
	sim.process_ic_cooling = 1; 
	sim.process_syn_cooling = 1; 
	sim.estimate_max_energies = 1; */

	sim.process_ic = 0; 
	sim.process_sy = 0; 
	sim.process_proton_syn = 0; 
	sim.process_proton_compton = 0; 
	sim.process_pp = 0;  
	sim.process_bethe_heitler = 0; 
	sim.process_photopion = 0; 
	sim.process_escape = 0 ; 
	sim.process_ad = 0; 
	sim.process_annihilation_emission = 0; 
	sim.process_ic_cooling = 0; 
	sim.process_syn_cooling = 0; 
	sim.estimate_max_energies = 0; 

	sim.solver_algorithm = 1; 

	if(COMPUTE_KERNAL) KER_Init(sim, ph);

	cout << "Kernel calculation returned" << endl;

	// // ======== simulation ========

	sim.Clear_Particle();

	dat->set_electrons(InitialElectrons); 
	cout << "Starting evolution" << endl;

	for (int i = 0; i < 1000; i++)
	{ 
		sim.EVO();
	}

	// // ======== output ========

	if (EXPORT_RESULT)
	{

		std::vector <double> gma_lin_f (dat->LepG, dat->LepG+BIN_X);
		std::vector <double> ele_lin_f (dat->LepE, dat->LepE+BIN_E);
		std::vector <double> pro_lin_f (dat->HadP, dat->HadP+BIN_P);

		std::vector <double> gma_lin_x (dat->ExPh, dat->ExPh+BIN_X);
		std::vector <double> ele_lin_x (dat->Ex,   dat->Ex+BIN_E);
		std::vector <double> pro_lin_x (dat->HEx,  dat->HEx+BIN_P);

		vec_to_file("output/y_gma_lin_"+sim_id+".dat",gma_lin_f);
		vec_to_file("output/x_gma_lin_"+sim_id+".dat",gma_lin_x);

		vec_to_file("output/y_ele_lin_"+sim_id+".dat",ele_lin_f);
		vec_to_file("output/x_ele_lin_"+sim_id+".dat",ele_lin_x);

		vec_to_file("output/y_pro_lin_"+sim_id+".dat",pro_lin_f);
		vec_to_file("output/x_pro_lin_"+sim_id+".dat",pro_lin_x);

		std::vector <double> NUm_lin_f (dat->NUm, dat->NUm+BIN_P);
		std::vector <double> NUe_lin_f (dat->NUe, dat->NUe+BIN_P);
		std::vector <double> NUmA_lin_f (dat->NUmA, dat->NUmA+BIN_P);
		std::vector <double> NUeA_lin_f (dat->NUeA, dat->NUeA+BIN_P);

		std::vector <double> NUm_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> NUe_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> NUmA_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> NUeA_lin_x (dat->HEx, dat->HEx+BIN_P);

		std::vector <double> Pip_lin_f (dat->Pip, dat->Pip+BIN_P);
		std::vector <double> Pim_lin_f (dat->Pim, dat->Pim+BIN_P);
		std::vector <double> Pi0_lin_f (dat->Pi0, dat->Pi0+BIN_P);

		std::vector <double> Pip_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> Pim_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> Pi0_lin_x (dat->HEx, dat->HEx+BIN_P);

		std::vector <double> MpL_lin_f (dat->MpL, dat->MpL+BIN_P);
		std::vector <double> MmL_lin_f (dat->MmL, dat->MmL+BIN_P);
		std::vector <double> MpR_lin_f (dat->MpR, dat->MpR+BIN_P);
		std::vector <double> MmR_lin_f (dat->MmR, dat->MmR+BIN_P);

		std::vector <double> MpL_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> MmL_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> MpR_lin_x (dat->HEx, dat->HEx+BIN_P);
		std::vector <double> MmR_lin_x (dat->HEx, dat->HEx+BIN_P);

		vec_to_file("output/y_nu1_lin_"+sim_id+".dat",NUm_lin_f);
		vec_to_file("output/x_nu1_lin_"+sim_id+".dat",NUm_lin_x);

		vec_to_file("output/y_nu2_lin_"+sim_id+".dat",NUe_lin_f);
		vec_to_file("output/x_nu2_lin_"+sim_id+".dat",NUe_lin_x);

		vec_to_file("output/y_nu3_lin_"+sim_id+".dat",NUmA_lin_f);
		vec_to_file("output/x_nu3_lin_"+sim_id+".dat",NUmA_lin_x);

		vec_to_file("output/y_nu4_lin_"+sim_id+".dat",NUeA_lin_f);
		vec_to_file("output/x_nu4_lin_"+sim_id+".dat",NUeA_lin_x);

		vec_to_file("output/y_muplusleft_lin_"+sim_id+".dat",MpL_lin_f);
		vec_to_file("output/x_muplusleft_lin_"+sim_id+".dat",MpL_lin_x);

		vec_to_file("output/y_muminusleft_lin_"+sim_id+".dat",MmL_lin_f);
		vec_to_file("output/x_muminusleft_lin_"+sim_id+".dat",MmL_lin_x);

		vec_to_file("output/y_muplusright_lin_"+sim_id+".dat",MpR_lin_f);
		vec_to_file("output/x_muplusright_lin_"+sim_id+".dat",MpR_lin_x);

		vec_to_file("output/y_muminusright_lin_"+sim_id+".dat",MmR_lin_f);
		vec_to_file("output/x_muminusright_lin_"+sim_id+".dat",MmR_lin_x);

		vec_to_file("output/y_piplus_lin_"+sim_id+".dat",Pip_lin_f);
		vec_to_file("output/x_piplus_lin_"+sim_id+".dat",Pip_lin_x);

		vec_to_file("output/y_piminus_lin_"+sim_id+".dat",Pim_lin_f);
		vec_to_file("output/x_piminus_lin_"+sim_id+".dat",Pim_lin_x);

		vec_to_file("output/y_pi0_lin_"+sim_id+".dat",Pi0_lin_f);
		vec_to_file("output/x_pi0_lin_"+sim_id+".dat",Pi0_lin_x);

		std::vector <double> x_phot_gev (dat->HExPh, dat->HExPh+BIN_X);

		vec_to_file("output/x_com_a_"+sim_id+".dat",x_phot_gev);

		vec_to_file("output/y_com_0_"+sim_id+".dat",sim.component_0);
		vec_to_file("output/y_com_1_"+sim_id+".dat",sim.component_1);
		vec_to_file("output/y_com_2_"+sim_id+".dat",sim.component_2);
		vec_to_file("output/y_com_3_"+sim_id+".dat",sim.component_3);
		vec_to_file("output/y_com_4_"+sim_id+".dat",sim.component_4);
		vec_to_file("output/y_com_5_"+sim_id+".dat",sim.component_5);
		vec_to_file("output/y_com_6_"+sim_id+".dat",sim.component_6);
		vec_to_file("output/y_com_7_"+sim_id+".dat",sim.component_7);
	}

	delete dat;

#endif




	auto TimeEnd = std::chrono::high_resolution_clock::now();

	std::cout<<"Wall time used: "<<std::chrono::duration<double,std::milli>(TimeEnd-TimeStart).count()<<" ms."<<std::endl;

	return 0;
}













