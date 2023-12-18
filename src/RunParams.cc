#include "AM3/RunParams.h"
#include "AM3/global_defs.h"
#include "AM3/consts.h"
#include <iostream>
#include <cmath>

using namespace std;

RunParams::RunParams()
	: mag_field(0.01),
	  escape_timescale(1e6),
	  escape_fraction_pairs(1.0),
	  escape_fraction_photons(1.0),
	  escape_fraction_protons(1.0),
	  escape_fraction_neutrons(1.0),
	  escape_fraction_pions(1.0),
	  escape_fraction_muons(1.0),
	  escape_fraction_neutrinos(1.0),
	  expansion_timescale(escape_timescale), // expansion_timescale = V / (dV/dt) (comoving)
	  electron_accel_factor_for_emax_estimate(1),	  // t_acc = eta * R_L/c = eta * E_el / (e*B*c)
	  proton_accel_factor_for_emax_estimate(1),	  // t_acc = eta * R_L/c = eta * E_p / (e*B*c)
	  estimated_electron_emax(1e10),
	  estimated_proton_emax(1e15),
	  pp_target_proton_density(0), // thermal protons for pp
	  powerlaw_injection_electrons_volume(4./3 * mathpi * pow(escape_timescale * c0,3)),
	  powerlaw_injection_electrons_luminosity(0.0),
	  powerlaw_injection_electrons_emin(1e7),
	  powerlaw_injection_electrons_ebreak(1e7),
	  powerlaw_injection_electrons_emax(1e13),
	  powerlaw_injection_electrons_index(2.0),
	  powerlaw_injection_electrons_index_above_break(2.0),
	  powerlaw_injection_electrons_cutoff_steepness(1.0),
	  powerlaw_injection_protons_volume(4./3 * mathpi * pow(escape_timescale * c0,3)),
	  powerlaw_injection_protons_luminosity(0.0),
	  powerlaw_injection_protons_emin(1e10),
	  powerlaw_injection_protons_ebreak(1e10),
	  powerlaw_injection_protons_emax(1e15),
	  powerlaw_injection_protons_index(2.0),
	  powerlaw_injection_protons_index_above_break(2.0),
	  powerlaw_injection_protons_cutoff_steepness(1.0),
	  dt(1e-3 * escape_timescale),
	  REG(1.0e-50) // To prevent numerical errors because of zeros
{};


void RunParams::Print_Params()
{
	cout << "AM3 params (comoving):\n" 
		<< "escape_timescale: " << escape_timescale << " s\n  with fractions: (" 
		<< "protons: " << escape_fraction_protons << ", " 
		<< "neutrons: " << escape_fraction_neutrons << ", " 
		<< "pions: " << escape_fraction_pions << ", " 
		<< "muons: " << escape_fraction_muons << ", " 
		<< "neutrinos: " << escape_fraction_neutrinos << ", " 
		<< "pairs: " << escape_fraction_pairs << ")\n" 
		<< "expansion_timescale: " << expansion_timescale << " s\n" 
		<< "t_adi: " << 3*expansion_timescale << " s\n" 
		<< "B: " << mag_field << " G\n" 
		<< "pp target density = " << pp_target_proton_density << " cm^-3\n" 
		<< "dt = " << dt << " s\n" 
		<< "eta_Bohm: electrons:" << electron_accel_factor_for_emax_estimate << ", protons: "
		<< proton_accel_factor_for_emax_estimate << endl
		<< "inj. el:\n  power density = " 
		<< powerlaw_injection_electrons_luminosity/powerlaw_injection_electrons_volume << " erg/s/cm^3, "
		<< "\n   Emin = " << powerlaw_injection_electrons_emin << " eV,\n   Ebreak = "
		<< powerlaw_injection_electrons_ebreak << " eV,\n   Emax = "
		<< powerlaw_injection_electrons_emax << " eV,\n   index = "
		<< powerlaw_injection_electrons_index << ",\n   index above break = "
		<< powerlaw_injection_electrons_index_above_break << ",\n   cut_off steepness = "
		<< powerlaw_injection_electrons_cutoff_steepness
		<< "\ninj. protons: power density = " 
		<< powerlaw_injection_protons_luminosity/powerlaw_injection_protons_volume << " erg/s/cm^3, "
		<< "\n   Emin = " << powerlaw_injection_protons_emin << " eV,\n   Ebreak = "
		<< powerlaw_injection_protons_ebreak << " eV,\n   Emax = "
		<< powerlaw_injection_protons_emax << " eV,\n   index = "
		<< powerlaw_injection_protons_index << ",\n   index above break = "
		<< powerlaw_injection_protons_index_above_break << ",\n   cut_off steepness = "
		<< powerlaw_injection_protons_cutoff_steepness
		<< endl << endl;
}