#include "AM3/Solver.h"

#include <chrono>
using std::chrono::steady_clock;
using std::chrono::duration_cast;
using std::chrono::duration;
using std::chrono::nanoseconds;

using std::endl; 
using std::cout;



SolverAlgorithm::SolverAlgorithm(
	std::string p_name, int NB, int PGO, double DX, double XUG, double LUC,
	double TUS, double HLS, double MR, double Dt,
	bool process_sy, bool process_quantum_syn_cooling, bool process_ic, bool process_decay,
	double threshold_cool_dom, double threshold_esc_dom, double threshold_matrix,
	bool simpleqintegration, bool verbose) : 
	particle_name(p_name), N_BINS(NB), PHOT_GRID_ORIGIN(PGO), DELTA_X(DX),
	X_UNIT_GEV(XUG), L_UNIT_CM(LUC), T_UNIT_S(TUS), HALF_LIFE_S(HLS), MASS_R(MR),
	delta_t(Dt), step_counter(0),
	process_sy(process_sy), process_quantum_syn_cooling(process_quantum_syn_cooling), 
	process_ic(process_ic), process_decay(process_decay),
	threshold_cool_dom(threshold_cool_dom), threshold_esc_dom(threshold_esc_dom),
	threshold_matrix(threshold_matrix), simpleqintegration(simpleqintegration),
	verbose(verbose)
{
	alpha_decay = new double[N_BINS];
	Asy = new double [N_BINS];
	Aic = new double [N_BINS];

	// for IC
	const int N_PHOT = N_BINS-PHOT_GRID_ORIGIN;
	ker_ic = new double * [N_BINS];
	for(int i=0; i<N_BINS; i++)
		ker_ic[i] = new double [N_PHOT];
	ker_status = 0;

	// decay rate (always const)
	const double mass_e = 0.511e-3;
	const double mass = MASS_R * mass_e; // in GeV
	for(int i=0; i<N_BINS; i++)
	{
		double gamma = exp(DELTA_X*i)*X_UNIT_GEV/mass;
		alpha_decay[i] = T_UNIT_S/HALF_LIFE_S / gamma;
		Asy[i] = 0;
		Aic[i] = 0;
	}
}

SolverAlgorithm::~SolverAlgorithm()
{
	delete [] Asy;
    delete [] Aic;
    delete [] alpha_decay;
	for(int i=0; i<N_BINS; i++)
		delete [] ker_ic[i];
	delete [] ker_ic;
}

void SolverAlgorithm::updateDeltaT(double dt_sec)
{
	delta_t = dt_sec / T_UNIT_S;
}


std::vector<double> SolverAlgorithm::evolve(
	double b_gauss, const std::vector<double> &n_phot, 
	std::vector<double> a_esc, std::vector<double> A_cool, 
	const std::vector<double> &q_inj, const std::vector<double> &n0)
{

	// check if syn, ic need to be calculated
	double sum_nphot = 0.0;
	for (int i = 0; i < n_phot.size(); i++) // std::vector<double*>::size_type
		sum_nphot += n_phot[i];
	if ((process_sy and b_gauss > 1.0e-12 // syn cooling
		 ) or
		(process_ic and sum_nphot > 1e-100 // IC cooling
		 ))
		add_syn_ic(A_cool, b_gauss, n_phot);
	
	// add decay
	if (process_decay)
	{
		if(verbose)
			cout << "added decay term" << endl;
		for (int i = 0; i < N_BINS; i++)
			a_esc[i] += alpha_decay[i];
	}

	a_esc[0] = a_esc[N_BINS - 1] = 0.0;
	A_cool[0] = A_cool[N_BINS - 1] = 0.0;

	// check if solver needs to be evolved
	double sum_qinj = 0;
	for (int i = 0; i < N_BINS; i++)
		sum_qinj += q_inj[i]* pow(L_UNIT_CM, -3) / T_UNIT_S;
	double sum_esc = 0.0;
	for (int i = 0; i < N_BINS; i++)
		sum_esc += a_esc[i] / T_UNIT_S;
	double sum_A = 0.0;
	for (int i = 0; i < N_BINS; i++)
		sum_A += abs(A_cool[i]) / T_UNIT_S;
	double sum_n = 0.0;
	for (int i = 0; i < N_BINS; i++)
		sum_n += n0[i]* pow(L_UNIT_CM, -3);
	
	// Only evolve if
	// 1) Something being injected (q > 1e-100)
	// 2) Nothing injected, but there are non-zero terms (n, A, a > 1e-100)
	double nothing = 1e-100;
	if ( // 1)
		(sum_qinj > nothing) or
		( // 2)
			sum_qinj < nothing and
			sum_n > nothing and // something there
			sum_A + sum_esc > nothing // some A or alpha term will cool
		))
	{
		std::vector<double> res(N_BINS, 0.0);
		try
		{
			res = solve_next_step(a_esc, A_cool, q_inj, n0);
		}
		catch(const std::exception& e)
		{
			std::cout << "Something went wrong in the solver - don't trust the results!" 
			<< " Rerun your code with verbosity=1 to debug" << std::endl;
			std::cerr << e.what() << '\n';
		}
		for (int i = 0; i < N_BINS; i++) res[i] = (res[i] > 0.0 ? res[i] : 0);
		return res;
	}
	else
	{
		if (verbose)
		{
			cout << "In SolverAlgorithm " << particle_name
				 << " : "
				 << "sum_A = " << sum_A
				 << ", sum_esc = " << sum_esc
				 << ", sum_qinj = " << sum_qinj
				 << ", sum_nphot = " << sum_nphot
				 << ", sum_n = " << sum_n
				 << ", process_sy = " << process_sy
				 << ", b_Gauss = " << b_gauss
				 << ", process_ic = " << process_ic
				 << ", process_decay = " << process_decay << endl
				 << "does not fulfill condition for evolving" << endl
				 << "Leaving " << particle_name << " unchanged." << endl;
		}

		// no change
		std::vector<double> res(N_BINS, 0.0);
		for (int i = 0; i < N_BINS; i++)
			res[i] = n0[i];
		return res;
	}
}

void SolverAlgorithm::add_syn_ic(
	std::vector<double> &A_cool, double b_gauss,
	const std::vector<double> &n_phot)
{
	if(verbose)
		cout << "add syn and ic" << endl;

	if (process_ic and ker_status == 0)
		compute_ic_ker();

	const double c_light = 3.0e10 * T_UNIT_S / L_UNIT_CM;
	const double sigma_t = 0.665e-24 / L_UNIT_CM / L_UNIT_CM;
	const double mass_e = 0.511e-3;
	const double erg_to_gev = 624.0;

	const double mass = MASS_R * mass_e; // in gev
	const int N_PHOT = N_BINS - PHOT_GRID_ORIGIN;

	double ub_Edimless = b_gauss * b_gauss / (8.0 * 3.1416 * mass_e / erg_to_gev) * L_UNIT_CM * L_UNIT_CM * L_UNIT_CM;
	double k_synch = (4.0 / 3.0) * c_light * sigma_t / MASS_R / MASS_R / MASS_R * ub_Edimless;

	for (int i = 0; i < N_BINS; i++)
	{
		double gamma = exp(DELTA_X*i) * X_UNIT_GEV / mass;
		Asy[i] = - process_sy * k_synch * gamma; // Asy < 0

		if (process_quantum_syn_cooling)
		{
			double x = 1.2 * pow(10, -8.0) * b_gauss / mass / pow(10, 9.0) * gamma;
			Asy[i] *= 1/pow((1+sqrt(2)*pow(x, (2.0/3.0))), 2.0); //interpolated function from Landau, cooling of charged particles
		}

		Aic[i] = 0;							   // Aic<0
		if (process_ic)
		{
			for (int j = 0; j < N_PHOT; j++)
				Aic[i] += - ker_ic[i][j] * n_phot[j] * DELTA_X; // Aic<0
		}
		A_cool[i] += Asy[i] + Aic[i];
	}
}
// IC cooling below
void SolverAlgorithm::compute_ic_ker()
{
	if (verbose)
		cout << "calc ic kernel" << endl;

	const double mass_e = 0.511e-3;
	const double mass = MASS_R * mass_e; // GeV

	const int N_PHOT = N_BINS - PHOT_GRID_ORIGIN;

	const double c_light = 3.0e10 * T_UNIT_S / L_UNIT_CM;
	const double sigma_t = 0.665e-24 / L_UNIT_CM / L_UNIT_CM;

	const double coeff = 3.0 / 16.0 * c_light * sigma_t * mass_e * mass_e;

	for (int i = 0; i < N_BINS; i++)
	{ // i photon, j particle

		double gm = exp(DELTA_X * i) * X_UNIT_GEV / mass; // gm = Lorentz factor

		for (int j = 0; j < N_PHOT; j++)
		{
			double eph = exp((PHOT_GRID_ORIGIN + j) * DELTA_X) * X_UNIT_GEV; // E_phot_GeV

			ker_ic[i][j] = coeff * Fic(gm, eph) / eph / eph / gm / gm / gm;
		}
	}

	ker_status = 1;
}

double SolverAlgorithm::Fic(double gamma, double Eph_GeV)
{
	double mass_mu = MASS_R * 0.511e-3;
	double gamma_bar = gamma + sqrt(gamma * gamma - 1.0 + 1.0e-10);
	double za = Eph_GeV / mass_mu * gamma_bar;
	double zb = Eph_GeV / mass_mu / gamma_bar;

	double y = gamma * (Fic_1(za) - Fic_1(zb)) - (Eph_GeV / mass_mu) * (Fic_2(za) - Fic_2(zb));

	return y > 0.0 ? y : 0.0;
}

double SolverAlgorithm::Fic_1(double z)
{
	return z < 0.1 ? 8.0 / 9.0 * z * z * z - 14.0 / 5.0 * z * z * z * z + 196.0 / 25.0 * z * z * z * z * z : (z + 6.0 + 3.0 / z) * log(1.0 + 2.0 * z) - (22.0 * z * z * z / 3.0 + 24.0 * z * z + 18.0 * z + 4.0) / (1.0 + 2.0 * z) / (1.0 + 2.0 * z) - 2.0 + 2.0 * polylog(-2.0 * z);
}

double SolverAlgorithm::Fic_2(double z)
{
	return z < 0.1 ? 4.0 * z * z / 3.0 - 128.0 * z * z * z / 45.0 + 7.0 * z * z * z * z : (z + 31.0 / 6.0 + 5.0 / z + 3.0 / 2.0 / z / z) * log(1.0 + 2.0 * z) - (22.0 * z * z * z / 3.0 + 28.0 * z * z + 103.0 * z / 3.0 + 17.0 + 3.0 / z) / (1.0 + 2.0 * z) / (1.0 + 2.0 * z) - 2.0 + polylog(-2.0 * z);
}

double SolverAlgorithm::polylog(double z)
{
	double y = 0.0;

	if (z >= 0.99)
		throw std::invalid_argument("in function SolverAlgorithm::polylog_2, z>0.9 out of range\n");
	else if (z >= -0.1 and z < 0.9)
		y = polylog_smallz(z);
	else if (z < -0.1 and z > -20.0)
		y = polylog_rk4(z);
	else
		y = polylog_largez(z);
	return y;
}

double SolverAlgorithm::polylog_smallz(double z)
{
	if (z < -0.1 or z > 0.9)
	{
		throw std::invalid_argument("in function SolverAlgorithm::polylog_smallz, argument z too large - requires -0.1<z<0.9 \n");
	}

	return z * (1.0 + z * (1.0 / 4.0 + z * (1.0 / 9.0 + z * (1.0 / 16.0 + z * (1.0 / 25.0 + z / 36.0)))));
}

double SolverAlgorithm::polylog_rk4(double z) // applies when z<-0.1
{
	double x = 0.1;
	double y = 0.0;
	const int N_INTG = 20;
	const double diff_x = (-z - 0.1) / N_INTG;

	if (z > -0.1)
	{
		throw std::invalid_argument("in function SolverAlgorithm::polylog_rk4, argument z should be z<-0.1\n");
	}

	for (int i = 0; i < N_INTG; i++)
	{
		double k1 = -diff_x * log(1.0 + x) / x;
		double k2 = -diff_x * log(1.0 + x + 0.5 * diff_x) / (x + 0.5 * diff_x);
		double k4 = -diff_x * log(1.0 + x + 1.0 * diff_x) / (x + 1.0 * diff_x);
		y += (1.0 / 6.0) * (k1 + k4) + (2.0 / 3.0) * k2;
		x += diff_x;
	}

	return -0.097605235 + y; // the number = Li2[-0.1]
}

double SolverAlgorithm::polylog_largez(double z)
{
	double x = -z;
	return -3.1415926 * 3.1415927 / 6.0 - 0.5 * log(x) * log(x) + 1.0 / x - 1.0 / 4.0 / x / x + 1.0 / 9.0 / x / x / x;
}

// end IC cooling

std::vector<double> SolverAlgorithm::solve_next_step(
	const std::vector<double> &a_esc, const std::vector<double> &A_cool,
	const std::vector<double> &q_inj, const std::vector<double> &n0)
{
	if (verbose)
		cout << "solving next step for " << particle_name << endl;

	// double threshold_cool = 1e-5;
	// double threshold_matrix = 1;
	int n_min_regime = 5;
	// start from top and find boundaries
	int imax = N_BINS - 2;
	// to skip empty high energy bins
	double nqint = 0;
	double threshold_inj_n0 = 1e-100 * pow(L_UNIT_CM, 3);
	// regime of solver:
	// 0: do nothing
	// 1: a_esc + q_inj relevant -> time-dep. analytical result assuming constant coefficients for next dt
	// 2: a_esc, A_cool, qinj relevant, 1/(A*dx) << dt : matrix solver
	// 3: a_esc, A_cool, qinj relevant, 1/(A*dx) >> dt : time-dep. analytical result assuming constant coefficients for next dt
	// 4: A_cool, qinj relevant, 1/(A*dx) >> dt : time-dep. analytical result assuming constant coefficients for next dt
	int regime = 0;
	int new_regime = 0;
	std::vector<double> n1(N_BINS, 0);
	// skip last 2 bins to avoid odd values
	for (int i = imax; i>0; i--)
	{
		// could add DX here but just shifts thershold value
		nqint += n0[i] + q_inj[i] * delta_t;
		if(nqint > threshold_inj_n0)
		{
			// only evolve if there are particles or significant injection
			// determine regime
			if(-A_cool[i] < threshold_esc_dom * a_esc[i])
			{
				// A term now negligible
				new_regime = 1;
			}
			else
			{
				// A now relevant
				if (delta_t < - threshold_matrix * DELTA_X / A_cool[i])
				{
					// matrix regime
					new_regime = 2;
				}
				else
				{
					// steady state for next dt
					// is alpha term relevant?
					if (a_esc[i] < - threshold_cool_dom * A_cool[i])
					{
						// neglect escape term -> saves second integral
						new_regime = 4;
					}
					else
					{
						// include second integral
						new_regime = 3;
					}
				}
			}
		}
		else
		{
			new_regime = 0;
		}
		if (verbose)
			cout << "regime at i=" << i << " : " << regime
				 << " ,new_regime :" << new_regime
				 << ", A[i]=" << A_cool[i] << " , a[i]=" << a_esc[i]
				 << ", dt=" << delta_t << " , -1/A_cool[i]/DELTA_X=" << -1 / A_cool[i] / DELTA_X
				 << ", q[i]=" << q_inj[i] << " , n0[i]=" << n0[i]
				 << ", n1[i]=" << n1[i] << ", nqint=" << nqint
				 << endl;

		// check if regime changed 
		// and if regime's energy range big enough (solver size)
		// or if we need to calc the low energy rest regime (i==1)
		if ((regime != new_regime and (imax - i > n_min_regime or i < n_min_regime)) or i == 1)
		{
			// change of regime
			// -> solve with corresponding solver
			// i is index where condition no longer fulfilled
			// -> solve n1 from [i+1, imax]
			int N = imax - i;
			auto tstart = steady_clock::now();
			
			if (verbose)
			{
				cout << "i=" << i << ": solving indices using regime " << regime << endl;
				for (int k = 0; k < N; k++)
					cout << i + 1 + k << ", ";
				cout << endl;
				auto tstart = steady_clock::now();
			}

			switch (regime)
			{
			case 1:
			{
				// a_esc, q_inj -> ss for dt
				std::vector<double> a(N, 0.0);
				std::vector<double> q(N, 0.0);
				std::vector<double> n(N, 0.0);
				for (int k = 0; k<N; k++)
				{
					a[k] = a_esc[i + 1 + k];
					q[k] = q_inj[i + 1 + k];
					n[k] = n0[i + 1 + k];
				}
				std::vector<double>  n1_regime = solve_steadystate_esc_inj(a, q, n);
				for (int k = 0; k < N; k++)
					n1[i + 1 + k] = n1_regime[k];
				break;
			}
			
			case 2:
			{
				// a_esc, q_inj, A_cool -> matrix
				// highest 2 elements from matrix solver are not used
				// -> effective q term needs to be added to imax -> q[N-1]
				int Nb = 10; // before
				int Na = 10; // after ()
				std::vector<double> a(N + Nb + Na+3, 0.0);
				std::vector<double> A(N + Nb + Na+3, 0.0);
				std::vector<double> q(N + Nb + Na+3, 0.0);
				std::vector<double> n(N + Nb + Na+3, 0.0);
				for (int k = 0; k < N + Nb + Na; k++)
				{
					if (i + 1 - Nb + k >= 0 and i + 1 - Nb + k < N_BINS)
					{
						a[k] = a_esc[i + 1 - Nb + k] + 1e-150;
						A[k] = A_cool[i + 1 - Nb + k] - 1e-150;
						q[k] = q_inj[i + 1 - Nb + k] + 1e-150;
						n[k] = n0[i + 1 - Nb + k] + 1e-150;
					}
				}
				// add effective q term from advection (A_cool)
				// if(imax + 1 < N_BINS)
				// 	q[N + Nb - 1 + shift_m] += - (
				// 		A_cool[imax+shift_out] * n1[imax+shift_out] -  
				// 		A_cool[imax+shift_out-1] * n1[imax+shift_out-1] ) / DELTA_X;
				std::vector<double> n1_regime = solve_matrix(a, A, q, n);
				// cout << "Na = " << Na << endl;
				// cout << "len n1_regime: " << n1_regime.size() << endl;
				for (int k = 0; k < N; k++)
					if (i + 1 + k >= 0 and i + 1 + k < N_BINS){
						n1[i + 1 + k] = n1_regime[k + Nb];
						// cout << "matrix write to ind " << i + 1 + k << " result of "
						// 	 << k + Nb << endl;
					}
				break;
			}

			case 3:
			{
				// a_esc, q_inj, A_cool -> ss for dt
				// add 20 bins before and after for larger grids in solver
				int Nb = 10; // before
				int Na = 10; // after
				std::vector<double> a(N + Nb + Na, 0.0);
				std::vector<double> A(N + Nb + Na, 0.0);
				std::vector<double> q(N + Nb + Na, 0.0);
				std::vector<double> n(N + Nb + Na, 0.0);
				for (int k = 0; k < N + Nb + Na; k++)
				{
					if (i + 1 - Nb + k >= 0 and i + 1 - Nb + k < N_BINS)
					{
						a[k] = a_esc[i + 1 - Nb + k] + 1e-150;
						A[k] = A_cool[i + 1 - Nb + k] - 1e-150;
						q[k] = q_inj[i + 1 - Nb + k] + 1e-150;
						n[k] = n0[i + 1 - Nb + k] + 1e-150;
					}	
				}
				// add effective q term from advection (A_cool) to last entry
				// if (imax + 1 < N_BINS)
				// 	q[N + Nb -1] += -A_cool[imax+1] * n1[imax+1] / DELTA_X;
				std::vector<double> n1_ext = solve_steadystate_esc_cool_inj(
					a, A, q, n, i-Nb);
				for (int k = 0; k < N; k++)
					if (i + 1 + k >= 0 and i + 1 + k < N_BINS)
						n1[i + 1 + k] = n1_ext[k + Nb];
				break;
			}

			case 4:
			{
				// q_inj, A_cool -> ss for dt
				// add 20 bins before and after for larger grids in solver
				int Nb = 10; // before
				int Na = 10; // after
				std::vector<double> A(N + Nb + Na, 0.0);
				std::vector<double> q(N + Nb + Na, 0.0);
				std::vector<double> n(N + Nb + Na, 0.0);
				for (int k = 0; k < N + Nb + Na; k++)
				{
					if (i + 1 - Nb + k >= 0 and i + 1 - Nb + k < N_BINS)
					{
						A[k] = A_cool[i + 1 - Nb + k] - 1e-150;
						q[k] = q_inj[i + 1 - Nb + k] + 1e-150;
						n[k] = n0[i + 1 - Nb + k] + 1e-150;
					}	
				}
				// add effective q term from advection (A_cool) to last entry
				// if (imax + 1 < N_BINS)
				// 	q[N + Nb -1] += -A_cool[imax+1] * n1[imax+1] / DELTA_X;
				std::vector<double> n1_ext = solve_steadystate_cool_inj(
					A, q, n, i-Nb);
				for (int k = 0; k < N; k++)
					if (i + 1 + k >= 0 and i + 1 + k < N_BINS)
						n1[i + 1 + k] = n1_ext[k + Nb];
				break;
			}
			default: // Nothing to be evolved in this regime
				break;
			}
			if(verbose)
			{
				// Read out timing of solver
				cout << "i=" << i << ": solved " << N << " indices using regime " << regime << endl; 
				cout << "it took " << duration_cast<nanoseconds>(steady_clock::now()-tstart).count() << " ns" << endl;
			}

			// Reset parameters
			imax = i;
			regime = new_regime;
			
		}

		
	} 
	// fixing left (low E) boundary condition = const 0.0
	n1[0] = n1[1] = 0.0;
	++step_counter;
	if(verbose)
		cout << "finished evolving " << particle_name << endl;
	return n1;
}


// solves the next step for all steps included in a/q/n0
std::vector<double> SolverAlgorithm::solve_steadystate_esc_inj(
	const std::vector<double> &a_esc,
	const std::vector<double> &q_inj, const std::vector<double> &n0)
{

	if (verbose)
		cout << particle_name << " using evolve_steadystate_esc_inj for " 
		     << a_esc.size() << " bins." << endl;

	// this method works if a_esc=const for delta_t
	int N = a_esc.size();
	std::vector<double> res(N, 0.0);
	for (int i = 0; i < N; i++)
	{
		double at = a_esc[i] * delta_t;

		if (at < 0.1)
		{
			// steady state: exponential function to second order
			res[i] = ((1.0 - at + 0.5 * at * at) * n0[i] +
					  (delta_t - 0.5 * delta_t * delta_t * a_esc[i]) * q_inj[i]);
		}

		else if (at >= 0.1 && at < 200.0)
		{
			// steady state: exponential
			res[i] = (exp(-at) * n0[i]			 // decay
					  + (q_inj[i] / a_esc[i]) * (1.0 - exp(-at)) // injected + decay
			);
		}

		else
		{
			// converged steady state approximation
			res[i] = q_inj[i] / a_esc[i];
		}
	}
	return res;
}

// does not solve first and last bin
std::vector<double> SolverAlgorithm::solve_steadystate_esc_cool_inj(
	const std::vector<double> &a_esc, const std::vector<double> &A_cool,
	const std::vector<double> &q_inj, const std::vector<double> &n0, const int i0)
{
	if (verbose)
		cout << particle_name << " using solve_steadystate_esc_cool_inj for "
			 << a_esc.size() << " bins." << endl;

	// assuming that A, a and q are const
	int N = a_esc.size();
	// init interpolations

	double x_ln[N];	// = x_grid, at i, value = exp(x_ln[i]) * X_UNIT_GEV GeV
	double mivA_ln[N]; // = ln(-1/A)
	double a_ln[N];	// = ln(-alpha * A^-1)
	double q_intg_lin[N]; // integrated values over q_lin
	double q2_intg_lin[N]; // integrated values over q_lin, extended array
	double q3_intg_lin[N]; // integrated values over q_lin, extended array

	for (int i = 0; i < N; i++)
	{
		x_ln[i] = DELTA_X * (i + i0);
		// mind the minus sign
		mivA_ln[i] = log(1.0 / (-A_cool[i] + 1e-200));
		// a_ln := ln(-alpha*ivA); linear values of alpha*ivA = -exp(a_ln)
		a_ln[i] = log((a_esc[i] + 1e-200) / (-A_cool[i] + 1e-200));
		q_intg_lin[i] = q2_intg_lin[i] = q3_intg_lin[i] = 0;
	}

	for (int i = 1; i < N; i++)
		q_intg_lin[i] = q_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X; // test

	int q1_q2_sep = 1;

	for (int i = 1; i < N - 1; i++)
	{
		if (q_inj[i] * DELTA_X / q_intg_lin[i] < 1.0e-15)
			break;
		q1_q2_sep++;
	} // get q1_q2_sep value.

	for (int i = q1_q2_sep; i < N; i++)
		q2_intg_lin[i] = q2_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X;

	int q2_q3_sep = q1_q2_sep;

	for (int i = q1_q2_sep; i < N - 1; i++)
	{
		if (q_inj[i] * DELTA_X / q2_intg_lin[i] < 1.0e-15)
			break;
		q2_q3_sep++;
	} // get q2_q3_sep value.

	for (int i = q2_q3_sep; i < N; i++)
		q3_intg_lin[i] = q3_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X;

	// std::cout <<" initialising spline on x ln \n";
	gsl_interp_accel *gsl_spl_ac_lna = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_lnmivA = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_ivB = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q2_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q3_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_n = gsl_interp_accel_alloc();

	// on (x_ln, a_ln)
	gsl_spline *gsl_spl_fn_lna = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, mivA_ln)
	gsl_spline *gsl_spl_fn_lnmivA = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, 1/b_lin)
	gsl_spline *gsl_spl_fn_ivB = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q_lin)
	gsl_spline *gsl_spl_fn_q = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q_intg_lin)
	gsl_spline *gsl_spl_fn_q_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q2_intg_lin)
	gsl_spline *gsl_spl_fn_q2_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q3_intg_lin)
	gsl_spline *gsl_spl_fn_q3_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, n0)
	gsl_spline *gsl_spl_fn_n = gsl_spline_alloc(gsl_interp_linear, N);

	gsl_spline_init(gsl_spl_fn_lnmivA, x_ln, mivA_ln, N);
	gsl_spline_init(gsl_spl_fn_q, x_ln, &q_inj[0], N);
	gsl_spline_init(gsl_spl_fn_q_intg, x_ln, q_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_q2_intg, x_ln, q2_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_q3_intg, x_ln, q3_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_lna, x_ln, a_ln, N);
	gsl_spline_init(gsl_spl_fn_n, x_ln, &n0[0], N);


	// 1) solve for y(x) -> energy y from which particle cools in dt to energy x
	// (equation C93)
	double y_ln[N];
	for (int i = 0; i < N; i++) y_ln[i]= 0;

	compute_y(N, x_ln, y_ln, gsl_spl_fn_ivB, gsl_spl_ac_ivB,
			  gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA);

	// 2) compute n1=n(t+dt) using eq. C.92
	std::vector<double> n1(N, 0);
	compute_n1_a_A(
		n1, N, x_ln, y_ln,
		a_esc, A_cool, q_inj, n0,
		gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA,
		gsl_spl_fn_n, gsl_spl_ac_n,
		gsl_spl_fn_lna, gsl_spl_ac_lna,
		gsl_spl_fn_q, gsl_spl_ac_q,
		gsl_spl_fn_q_intg, gsl_spl_ac_q_intg,
		gsl_spl_fn_q2_intg, gsl_spl_ac_q2_intg,
		gsl_spl_fn_q3_intg, gsl_spl_ac_q3_intg,
		q1_q2_sep, q2_q3_sep);

	gsl_spline_free(gsl_spl_fn_lna);
	gsl_spline_free(gsl_spl_fn_lnmivA);
	gsl_spline_free(gsl_spl_fn_ivB);
	gsl_spline_free(gsl_spl_fn_q);
	gsl_spline_free(gsl_spl_fn_q_intg);
	gsl_spline_free(gsl_spl_fn_q2_intg);
	gsl_spline_free(gsl_spl_fn_q3_intg);
	gsl_spline_free(gsl_spl_fn_n);

	gsl_interp_accel_free(gsl_spl_ac_lna);
	gsl_interp_accel_free(gsl_spl_ac_lnmivA);
	gsl_interp_accel_free(gsl_spl_ac_ivB);
	gsl_interp_accel_free(gsl_spl_ac_q);
	gsl_interp_accel_free(gsl_spl_ac_q_intg);
	gsl_interp_accel_free(gsl_spl_ac_q2_intg);
	gsl_interp_accel_free(gsl_spl_ac_q3_intg);
	gsl_interp_accel_free(gsl_spl_ac_n);
	return n1;
}


// does not solve first and last bin
std::vector<double> SolverAlgorithm::solve_steadystate_cool_inj(
	const std::vector<double> &A_cool,
	const std::vector<double> &q_inj, const std::vector<double> &n0, const int i0)
{
	if (verbose)
		cout << particle_name << " using solve_steadystate_cool_inj for "
			 << A_cool.size() << " bins." << endl;

	// assuming that A and q are const
	int N = A_cool.size();
	// init interpolations

	double x_ln[N];	// = x_grid, at i, value = exp(x_ln[i]) * X_UNIT_GEV GeV
	double mivA_ln[N]; // = ln(-1/A)

	double q_intg_lin[N]; // integrated values over q_lin
	double q2_intg_lin[N]; // integrated values over q_lin, extended array
	double q3_intg_lin[N]; // integrated values over q_lin, extended array

	for (int i = 0; i < N; i++)
	{
		x_ln[i] = DELTA_X * (i + i0);
		// mind the minus sign
		mivA_ln[i] = log(1.0 / (-A_cool[i] + 1e-200));
		q_intg_lin[i] = q2_intg_lin[i] = q3_intg_lin[i] = 0;
	}

	for (int i = 1; i < N; i++)
		q_intg_lin[i] = q_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X; 

	int q1_q2_sep = 1;

	for (int i = 1; i < N - 1; i++)
	{
		if (q_inj[i] * DELTA_X / q_intg_lin[i] < 1.0e-15)
			break;
		q1_q2_sep++;
	} // get q1_q2_sep value.

	for (int i = q1_q2_sep; i < N; i++)
		q2_intg_lin[i] = q2_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X;

	int q2_q3_sep = q1_q2_sep;

	for (int i = q1_q2_sep; i < N - 1; i++)
	{
		if (q_inj[i] * DELTA_X / q2_intg_lin[i] < 1.0e-15)
			break;
		q2_q3_sep++;
	} // get q2_q3_sep value.

	for (int i = q2_q3_sep; i < N; i++)
		q3_intg_lin[i] = q3_intg_lin[i - 1] + 0.5 * (q_inj[i] + q_inj[i - 1]) * DELTA_X;

	// std::cout <<" initialising spline on x ln \n";
	gsl_interp_accel *gsl_spl_ac_lnmivA = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_ivB = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q2_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_q3_intg = gsl_interp_accel_alloc();
	gsl_interp_accel *gsl_spl_ac_n = gsl_interp_accel_alloc();

	// on (x_ln, mivA_ln)
	gsl_spline *gsl_spl_fn_lnmivA = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, 1/b_lin)
	gsl_spline *gsl_spl_fn_ivB = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q_lin)
	gsl_spline *gsl_spl_fn_q = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q_intg_lin)
	gsl_spline *gsl_spl_fn_q_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q2_intg_lin)
	gsl_spline *gsl_spl_fn_q2_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, q3_intg_lin)
	gsl_spline *gsl_spl_fn_q3_intg = gsl_spline_alloc(gsl_interp_linear, N);
	// on (x_ln, n0)
	gsl_spline *gsl_spl_fn_n = gsl_spline_alloc(gsl_interp_linear, N);

	gsl_spline_init(gsl_spl_fn_lnmivA, x_ln, mivA_ln, N);
	gsl_spline_init(gsl_spl_fn_q, x_ln, &q_inj[0], N);
	gsl_spline_init(gsl_spl_fn_q_intg, x_ln, q_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_q2_intg, x_ln, q2_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_q3_intg, x_ln, q3_intg_lin, N);
	gsl_spline_init(gsl_spl_fn_n, x_ln, &n0[0], N);


	// 1) solve for y(x) -> energy y from which particle cools in dt to energy x
	// (equation C93)
	double y_ln[N];
	for (int i = 0; i < N; i++) y_ln[i]= 0;

	compute_y(N, x_ln, y_ln, gsl_spl_fn_ivB, gsl_spl_ac_ivB,
			  gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA);

	// 2) compute n1=n(t+dt) using eq. C.92
	std::vector<double> n1(N, 0);
	compute_n1_A(
		n1, N, x_ln, y_ln,
		A_cool, q_inj, n0,
		gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA,
		gsl_spl_fn_n, gsl_spl_ac_n,
		gsl_spl_fn_q, gsl_spl_ac_q,
		gsl_spl_fn_q_intg, gsl_spl_ac_q_intg,
		gsl_spl_fn_q2_intg, gsl_spl_ac_q2_intg,
		gsl_spl_fn_q3_intg, gsl_spl_ac_q3_intg,
		q1_q2_sep, q2_q3_sep);

	gsl_spline_free(gsl_spl_fn_lnmivA);
	gsl_spline_free(gsl_spl_fn_ivB);
	gsl_spline_free(gsl_spl_fn_q);
	gsl_spline_free(gsl_spl_fn_q_intg);
	gsl_spline_free(gsl_spl_fn_q2_intg);
	gsl_spline_free(gsl_spl_fn_q3_intg);
	gsl_spline_free(gsl_spl_fn_n);

	gsl_interp_accel_free(gsl_spl_ac_lnmivA);
	gsl_interp_accel_free(gsl_spl_ac_ivB);
	gsl_interp_accel_free(gsl_spl_ac_q);
	gsl_interp_accel_free(gsl_spl_ac_q_intg);
	gsl_interp_accel_free(gsl_spl_ac_q2_intg);
	gsl_interp_accel_free(gsl_spl_ac_q3_intg);
	gsl_interp_accel_free(gsl_spl_ac_n);
	return n1;
}

// does not solve last 2 bins
std::vector<double> SolverAlgorithm::solve_matrix(
	const std::vector<double> &a_esc, const std::vector<double> &A_cool,
	const std::vector<double> &q_inj, const std::vector<double> &n0)
{
	if (verbose)
		cout << particle_name << " using evolve_matrix for "
			 << a_esc.size() << " bins." << endl;

	int N = a_esc.size();
	double DiffAL[N], DiffBL[N], DiffDL[N], TempNVE[N];
	double PerRightE[N], PerDiagE[N], PerLeftE[N];
	double TriSuperE[N], TriDiagE[N], TriSubE[N], TriQE[N];

	double n1[N];
	for (int i = 0; i < N; i++)
	{
		n1[i] = 0;
		DiffAL[i] = DiffBL[i] = DiffDL[i] = TempNVE[i] = 0.0;
		PerRightE[i] = PerDiagE[i] = PerLeftE[i] = 0.0;
		TriSuperE[i] = TriDiagE[i] = TriSubE[i] = TriQE[i] = 0.0;
	}

	// fill tridiagonal matrix and PertMat for right-hand-side vector tempNV
	construct_trid_mat(
		a_esc, A_cool, q_inj, 
		DiffAL, DiffBL, DiffDL, PerLeftE, PerDiagE, PerRightE,
		TriSuperE, TriDiagE, TriSubE, TriQE, TempNVE);
	
	// tempNV = M * n0, M = PertMat
	MatOP_TriDiagMDotV(TempNVE, PerLeftE, PerDiagE, PerRightE, &n0[0], N);

	// TempNVE = (1-M) * n0 + q*dt
	for (int i = 0; i < N; i++)
		TempNVE[i] = -TempNVE[i] + TriQE[i] + n0[i];

	// solve tridiag matrix system, solution written to n1
	Solve_TriDiagMat(TriDiagE, TriSuperE, TriSubE, TempNVE, n1, N); 

	std::vector<double> next_spectrum(N, 0);
	for (int i = 0; i < N; i++)
		next_spectrum[i] = n1[i];

	// boudnary condition as in the evolve_hybrid solver
	// next_spectrum[0] = next_spectrum[1] = 0.0;
	return next_spectrum;
}

// ##################### matrix solver ######################################### 
void SolverAlgorithm::construct_trid_mat(
	const std::vector<double> a_esc, const std::vector<double> &A_cool, 
	const std::vector<double> &q_inj,
	double *DiffAL, double *DiffBL, double *DiffDL,
	double *PerLeftE, double *PerDiagE, double *PerRightE,
	double *TriSuperE, double *TriDiagE, double *TriSubE,
	double *TriQE, double *TempNVE)
{

	double r = 0.5 * delta_t / DELTA_X;

	int size = a_esc.size();
	double B = 1e-100;

	for (int i = 0; i < size - 1; i++)
	{
		double rA = A(i, 0, 1.0, 1.0, A_cool); // initial value delta=0.5
		double rB = B;
		double rD = 0.5;

		for (int j = 0; j < 2; j++)
		{
			rA = A(i, 1, rA, rB, A_cool); // iterate once;
			rB = B;
			rD = chc_delta(1, rA, rB); // calculate delta using initial value
		}

		DiffAL[i] = rA; // = delta*A[i] + (1-delta)*A[i+1]
		DiffBL[i] = rB; // = 0
		DiffDL[i] = rD; // delta
	}

	DiffAL[0] = DiffAL[size - 1] = DiffBL[0] = DiffBL[size - 1] = 0.0;
	DiffDL[0] = DiffDL[size - 1] = 0.5;

	for (int i = 1; i < size; i++)
	{
		double p1 = (1.0 - DiffDL[i]) * DiffAL[i] - DiffBL[i] / DELTA_X;

		double p3 = DiffDL[i] * DiffAL[i] - (1.0 - DiffDL[i - 1]) * DiffAL[i - 1] +
					(DiffBL[i] + DiffBL[i - 1]) / DELTA_X;

		double p4 = DELTA_X;

		double p5 = -DiffDL[i - 1] * DiffAL[i - 1] - DiffBL[i - 1] / DELTA_X;

		PerRightE[i] = r * p1;

		PerDiagE[i] = r * (p3 + p4 * a_esc[i]);

		PerLeftE[i] = r * p5;
	}

	PerRightE[0] = 0.0;

	PerDiagE[0] = 0.0;

	PerLeftE[0] = 0.0;

	for (int i = 1; i < size - 1; i++)
	{
		TriSuperE[i] = PerRightE[i];

		TriDiagE[i] = 1.0 + PerDiagE[i];

		TriSubE[i - 1] = PerLeftE[i];

		TriQE[i] = q_inj[i] * delta_t; // injection term here.
	}

	TriSuperE[0] = PerRightE[0];

	TriDiagE[0] = 1.0 + PerDiagE[0];

	TriSuperE[size - 1] = 0.0;

	TriDiagE[size - 1] = 1.0 + PerDiagE[size - 1];

	TriSubE[size - 2] = PerLeftE[size - 1];

	TriSubE[size - 1] = 0.0;
}

// i=index on E-grid, j=number of iteration, p=A_+ , q=B_+
double SolverAlgorithm::A(int i, int j, double p, double q, const std::vector<double> &A_total)
{
	double d0 = chc_delta(j, p, q);
	return d0 * A_total[i] + (1.0 - d0) * A_total[i + 1];
}

// k=number of iteration, p=A_+ , q=B_+
double SolverAlgorithm::chc_delta(int k, double p, double q)
{
	if (k == 0)
		return 0.5;

	else
	{
		double w = -(p / q) * DELTA_X;

		if (w > -0.01 && w < 0.01)
			return 0.5;
		else if (w > 50.0)
			return 1.0 / w;
		else if (w < -50.0)
			return 1.0;
		else
			return 1.0 / w - 1.0 / (exp(w) - 1.0);
	}
}

// matrix product with vector Vec (optimized for tridiagonal matrix)
void SolverAlgorithm::MatOP_TriDiagMDotV(
	double *Res, double *DiagL, double *Diag, double *DiagR, const double *Vec, int size)
{
	for (int i = 1; i < size - 1; i++)
		Res[i] = DiagL[i] * Vec[i - 1] + Diag[i] * Vec[i] + DiagR[i] * Vec[i + 1];
	// boundaries
	Res[0] = Diag[0] * Vec[0] + DiagR[0] * Vec[1];
	Res[size - 1] = DiagL[size - 1] * Vec[size - 2] + Diag[size - 1] * Vec[size - 1];
}

// solve tridiag matrix system
void SolverAlgorithm::Solve_TriDiagMat(
	double *TriDiagE, double *TriSuperE, double *TriSubE, double *TempNVE, 
	double *result, int size)
{

	gsl_vector_view b1 = gsl_vector_view_array(TempNVE, size);
	gsl_vector_view d1 = gsl_vector_view_array(TriDiagE, size);
	gsl_vector_view e1 = gsl_vector_view_array(TriSuperE, size - 1);
	gsl_vector_view f1 = gsl_vector_view_array(TriSubE, size - 1);
	gsl_vector_view x1 = gsl_vector_view_array(result, size);

	// solve A x = b for x
	int trid_status = gsl_linalg_solve_tridiag(
		&d1.vector, // diagonal
		&e1.vector, // above (super) diagonal
		&f1.vector, // below (sub) diagonal
		&b1.vector, // term on the other side (b)
		&x1.vector); // solution
	if (trid_status != 0)
		throw trid_status;
}





// ##################### steady state solver including A #######################

void SolverAlgorithm::compute_y(
	int N, double*x_ln, double*y_ln,
	gsl_spline *gsl_spl_fn_ivB, gsl_interp_accel *gsl_spl_ac_ivB,
	gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA)
{
	if(verbose)
		cout << "computing y - filling b_lin" << endl;
	// b_lin = B(x_ln[i]), b_lin>0
	double b_lin[N];
	b_lin[0] = 0;
	// std::cout << "\n spline interpolation to compute y \n ";
	for (int i = 1; i < N; i++)
	{
		double delta_b = rk4_gslspl_b(
			x_ln[i - 1], x_ln[i], 10, x_ln[0], x_ln[N-1],
			gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA);
		// std::cout << " i: "  << i << " delta b: " << delta_b << ' ' ;

		double set_delta_b_min = b_lin[i - 1] * 1.0e-15; // to prevent underflow (b_lin must be numerically increasing); the trickiest parameter in code.
		// std::cout << "delta b min: " << set_delta_b_min << ' ' ;

		delta_b = delta_b < set_delta_b_min ? set_delta_b_min : delta_b;
		// std::cout << "delta b: " << delta_b << ' ' ;

		b_lin[i] = b_lin[i - 1] + delta_b;

		if (!(b_lin[i] > b_lin[i - 1]))
		{
			// float dir = std::nextafter(b_lin[i-1], INFINITY); //
			double dir = std::max(b_lin[i - 1] + 1.0, b_lin[i - 1] * 1.0);
			double next = std::nextafter(b_lin[i - 1], dir);
			// float next = std::nexttoward(b_lin[i-1], dir);
			b_lin[i] = next;
			// std::cout << "i " << i << " delta b, b_lin, b_lin next with nexttoward: " <<  delta_b << ", " << b_lin[i-1] << ", " << b_lin[i] << " \n";
		}
	}

	gsl_spline_init(gsl_spl_fn_ivB, b_lin, x_ln, N); // mind the order : (b_lin, x_ln)

	double b_max = b_lin[N - 1];
	double x_max = x_ln[N - 1];

	// for (int i = 0; i < N; i++)
	// 	y_ln[i] = 0.0;

	if (verbose)
		cout << "computing y - filling y" << endl;

	for (int i = 0; i < N; i++)
	{
		y_ln[i] = x_max - 1.0e-3 * DELTA_X; // default value set near the right border of x_grid

		if (b_lin[i] + delta_t < b_max)
			y_ln[i] = gsl_spline_eval(gsl_spl_fn_ivB, b_lin[i] + delta_t, gsl_spl_ac_ivB);
	}
}

// related to function B(x)
double SolverAlgorithm::rk4_gslspl_b(
	double lower, double upper, const int N_INTG, double x_min, double x_max,
	gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA)
{

	// if (verbose)
	// 	cout << "caling rk4_gslspl_b" << endl;
	double x = lower; // to avoid touching lower boundary of interpolation.
	double y = 0.0;

	const double diff_x = (upper - lower) / N_INTG;
	// const double x_min = x_ln[0];
	// const double x_max = x_ln[N_BINS - 1];
	// std::cout << " xmin, xmax, diff x "<< x_min << ", " << x_max << ", "<< diff_x <<" \n" ;

	for (int i = 0; i < N_INTG; i++)
	{
		if (x < x_min or x + 1.0 * diff_x > x_max)
			continue;
		else
		{
			double k1 = diff_x * exp(gsl_spline_eval(gsl_spl_fn_lnmivA, x, gsl_spl_ac_lnmivA));
			double k2 = diff_x * exp(gsl_spline_eval(gsl_spl_fn_lnmivA, x + 0.5 * diff_x, gsl_spl_ac_lnmivA));
			double k4 = diff_x * exp(gsl_spline_eval(gsl_spl_fn_lnmivA, x + 1.0 * diff_x, gsl_spl_ac_lnmivA));
			y += (1.0 / 6.0) * (k1 + k4) + (2.0 / 3.0) * k2;
			// std::cout << " k1, k2 , k4"<< k1 << ",  "<<k2 << ",  "<<k4 << "    ";
			// std::cout << " y " << y << " \n";
			x += diff_x;
		}
	}

	return y;
}

void SolverAlgorithm::compute_n1_a_A(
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
	int q1_q2_sep, int q2_q3_sep)
{
	if (verbose)
		cout << "computing n1" << endl;

	for(int i=1; i<N-1; i++)
	{
		// use analytical asymptotic solution if energy loss rate is low
		if( y_ln[i]-x_ln[i] < 1.0e-4 ) 
		{
			double effective_duration = a_esc[i]*delta_t>1.0e-4? (exp(-a_esc[i]*delta_t)-1.0)/a_esc[i] : -delta_t;
			n1[i] = n0[i] * exp(-a_esc[i] * delta_t) - q_inj[i] * effective_duration;
		}

		else 
		{
			// numerical integration
			double ny = gsl_spline_eval(gsl_spl_fn_n, y_ln[i], gsl_spl_ac_n);

			// double ivAx = -exp(gsl_spline_eval(gsl_spl_fn_lnmivA, x_ln[i], gsl_spl_ac_lnmivA));

			double ivAy = -exp(gsl_spline_eval(gsl_spl_fn_lnmivA, y_ln[i], gsl_spl_ac_lnmivA));

			double Aratio = 1/A_cool[i]/ivAy;

			double lnloss = rk4_gslspl_a(
				x_ln[i], y_ln[i], 5, x_ln[0], x_ln[N-1], gsl_spl_fn_lna, gsl_spl_ac_lna);

			double loss = lnloss < -100.0 ? 0.0 : exp(lnloss);

			int outer_intg_points_per_bin = 2;

			double injection = 0;
			if (simpleqintegration)
			{
				injection = rk4_gslspl_q(
					x_ln[i], y_ln[i], outer_intg_points_per_bin, x_ln, x_ln[0], x_ln[N - 1],
					gsl_spl_fn_lna, gsl_spl_ac_lna,
					gsl_spl_fn_q, gsl_spl_ac_q,
					gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA);

			}
			else
			{
				injection = simple_integral_q(
					x_ln[i], y_ln[i], outer_intg_points_per_bin, x_ln, x_ln[0], x_ln[N - 1],
					gsl_spl_fn_lna, gsl_spl_ac_lna,
					gsl_spl_fn_q, gsl_spl_ac_q,
					gsl_spl_fn_lnmivA, gsl_spl_ac_lnmivA);
			}
			
				
			n1[i] = ny * Aratio * loss + injection;
		}
	}

	n1[N-1] = 0.0; // fix the boundary condition
}


void SolverAlgorithm::compute_n1_A(
	std::vector<double> &n1, int N, double *x_ln, double *y_ln,
	const std::vector<double> &A_cool,
	const std::vector<double> &q_inj, const std::vector<double> &n0,
	gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA,
	gsl_spline *gsl_spl_fn_n, gsl_interp_accel *gsl_spl_ac_n,
	gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
	gsl_spline *gsl_spl_fn_q_intg, gsl_interp_accel *gsl_spl_ac_q_intg,
	gsl_spline *gsl_spl_fn_q2_intg, gsl_interp_accel *gsl_spl_ac_q2_intg,
	gsl_spline *gsl_spl_fn_q3_intg, gsl_interp_accel *gsl_spl_ac_q3_intg,
	int q1_q2_sep, int q2_q3_sep)
{
	if (verbose)
		cout << "computing n1" << endl;

	for(int i=1; i<N-1; i++)
	{
		// particles basically don't move in E (compare 1e-2 to DELTA_X = 0.1)
		if( y_ln[i]-x_ln[i] < 1.0e-4 ) 
		{
			// use analytical asymptotic solution if energy flow rate is low
			n1[i] = n0[i] + q_inj[i] * delta_t;
		}

		else 
		{
			// numerical integration
			double ny = gsl_spline_eval(gsl_spl_fn_n, y_ln[i], gsl_spl_ac_n);

			double mivAy = -exp(gsl_spline_eval(gsl_spl_fn_lnmivA, y_ln[i], gsl_spl_ac_lnmivA));

			double intgd_injection = 0.0;

			double injection1_0 = gsl_spline_eval(gsl_spl_fn_q_intg,  x_ln[i], gsl_spl_ac_q_intg);
			double injection1_1 = gsl_spline_eval(gsl_spl_fn_q_intg,  y_ln[i], gsl_spl_ac_q_intg);

			double injection2_0 = gsl_spline_eval(gsl_spl_fn_q2_intg, x_ln[i], gsl_spl_ac_q2_intg);
			double injection2_1 = gsl_spline_eval(gsl_spl_fn_q2_intg, y_ln[i], gsl_spl_ac_q2_intg);

			double injection3_0 = gsl_spline_eval(gsl_spl_fn_q3_intg, x_ln[i], gsl_spl_ac_q3_intg);
			double injection3_1 = gsl_spline_eval(gsl_spl_fn_q3_intg, y_ln[i], gsl_spl_ac_q3_intg);

			if(i<q1_q2_sep)
				intgd_injection = injection1_1 - injection1_0;
			else if(i<q2_q3_sep)
				intgd_injection = injection2_1 - injection2_0;
			else 
				intgd_injection = injection3_1 - injection3_0;
			// remember that A is negative
			n1[i] = - ny / A_cool[i] / mivAy - intgd_injection / A_cool[i];
		}
	}

	n1[N-1] = 0.0; // fix the boundary condition
}

// inner integration result, not the exp(\int)
double SolverAlgorithm::rk4_gslspl_a(
	double lower, double upper, const int N_INTG, double x_min, double x_max,
	gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna)
{
	// if (verbose)
	// 	cout << "calling rk4_gslspl_a" << endl;

	if (lower < x_min or upper > x_max)
	{
		std::cout << "in rk4_gslspl_a, " << upper << " > " << x_max << std::endl;
		throw std::invalid_argument("in function rk4_gslspl_a, integration range out of bound\n");
	}

	const double diff_x = (upper - lower) / N_INTG;

	double x = lower;
	double y = 0.0;

	for (int i = 0; i < N_INTG; i++)
	{

		double k1_lnloss = gsl_spline_eval(gsl_spl_fn_lna, x, gsl_spl_ac_lna);
		double k2_lnloss = gsl_spline_eval(gsl_spl_fn_lna, x + 0.5 * diff_x, gsl_spl_ac_lna);
		double k4_lnloss = gsl_spline_eval(gsl_spl_fn_lna, x + 1.0 * diff_x, gsl_spl_ac_lna);

		double k1_loss = k1_lnloss < -200 ? 0.0 : exp(k1_lnloss);
		double k2_loss = k2_lnloss < -200 ? 0.0 : exp(k2_lnloss);
		double k4_loss = k4_lnloss < -200 ? 0.0 : exp(k4_lnloss);

		double k1 = -diff_x * k1_loss;
		double k2 = -diff_x * k2_loss;
		double k4 = -diff_x * k4_loss;
		y += (1.0 / 6.0) * (k1 + k4) + (2.0 / 3.0) * k2;
		x += diff_x;
	}

	return y;
}

double SolverAlgorithm::rk4_gslspl_q(
	double lower, double upper, const int N_INTG_OUTER_PER_BIN, 
	double * x_ln, double x_min, double x_max,
	gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna,
	gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
	gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA)
{
	if (verbose)
		cout << "calling rk4_gslspl_q" << endl;

	if(lower<x_min or upper>x_max)
	{
		throw std::invalid_argument("in function rk4_gslspl_q, integration range out of bound\n");
	}

	if(lower>=upper)
	{
		throw std::invalid_argument("in function rk4_gslspl_q, integration bound lower >= upper occurred \n");
	}

	double y = 0.0;

	// This 1-bin integral condition is tricky when the cooling time is not-monotic
	double abs_alpha_ivA = exp(gsl_spline_eval(gsl_spl_fn_lna, lower, gsl_spl_ac_lna) );

	double I_alpha_ivA = (upper-lower) * abs_alpha_ivA;

	if(I_alpha_ivA<1.0e-3) 
	{
		if (verbose)
			cout << "I_alpha_ivA<1.0e-3 -> perform only outer integral" << endl;
		// if alpha is ~ 0.0, inner integral ~ 0.0; perform outer integration only (single layer)

		// adjusting N_intg_points  

		const int N_min = 10;
		const int N_eff = (int)((upper-lower)/0.1);
		const int N_pts = N_min>N_eff?N_min:N_eff;

		double diff_x = (upper-lower)/N_pts;

		double x_prime = lower;

		for(int i=0; i<N_pts; i++)
		{		
			double k1 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime,            gsl_spl_ac_q);
			double k2 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime+0.5*diff_x, gsl_spl_ac_q);
			double k4 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime+1.0*diff_x, gsl_spl_ac_q);

			y += (1.0/6.0)*(k1+k4)+(2.0/3.0)*k2;
			x_prime += diff_x;
		}
		y *= exp( gsl_spline_eval(gsl_spl_fn_lnmivA, lower, gsl_spl_ac_lnmivA) );
	}

	else
	{
		// search for effective upper boundary of the integration

		double upper_eff = upper;
		double range = upper-lower;
		const int N_OUTER_INIT = 10;
		const int N_INNER_INIT = 10;

		double diff_x = range/N_OUTER_INIT;

		if (diff_x/lower < 1.0e-10)
		{
			std::cout << "lower bound = " << lower << std::endl;
			std::cout << "upper bound = " << upper_eff << std::endl;
			throw std::invalid_argument("in function rk4_gslspl_q, integration range too narrow \n");
		}

		bool stat_reduced_range = 0;

		// rk4_gslspl_a = int_x'^x alpha/A dx'' is the argument of 
		// exponential term in the Green's function. It is negative and large values
		// result large suppression and negligible effect of injection at such
		// high energies. We thus terminate the outer integral at an effective
		// boundary where the effect of the Green's function becomes dominant
		if (verbose)
			cout << "rk4_gslspl_a " << rk4_gslspl_a(lower, lower + diff_x, N_INNER_INIT, x_min, x_max, gsl_spl_fn_lna, gsl_spl_ac_lna) << endl;
		// loop to lower limit for decreasing cooling time (increasing A) to 
		// neglect irrelevant energy range
		while (
			rk4_gslspl_a(
				lower, lower + diff_x, N_INNER_INIT, x_min, x_max, 
				gsl_spl_fn_lna, gsl_spl_ac_lna
			) < -2.0)
		{
			upper_eff -= 0.5 * range;
			range = upper_eff - lower;
			diff_x = range/N_OUTER_INIT;
			stat_reduced_range = 1;
			if (verbose)
				cout << "loop1: upper eff:" << upper_eff << endl;
		}
		
		// refinement loop to make sure to not cut away too much
		// only needed if range was reduced, can continue forever if cooling 
		// time rises
		if(stat_reduced_range)
		{
			while (
				rk4_gslspl_a(
					lower, lower + diff_x, N_INNER_INIT, x_min, x_max, 
					gsl_spl_fn_lna, gsl_spl_ac_lna
				) > -0.8)
			{
				upper_eff += 0.5 * range;
				if (verbose)
					cout << "loop2: upper eff:" << upper_eff << endl;
			}
		}
		else
		{
			upper_eff = 0.99*x_max;
		}
		

		// adjusting N_intg_points  

		const int N_min = 10;
		const int N_eff = (int)((upper_eff-lower)/0.1);
		const int N_pts = N_min>N_eff?N_min:N_eff;

		diff_x = (upper_eff-lower)/N_pts;

		double x_prime = lower;

		for(int i=0; i<N_pts; i++)
		{

			double k1_lnloss = rk4_gslspl_a(lower, x_prime, N_INNER_INIT, x_min, x_max, gsl_spl_fn_lna, gsl_spl_ac_lna);
			double k2_lnloss = rk4_gslspl_a(lower, x_prime + 0.5 * diff_x, N_INNER_INIT, x_min, x_max, gsl_spl_fn_lna, gsl_spl_ac_lna);
			double k4_lnloss = rk4_gslspl_a(lower, x_prime + 1.0 * diff_x, N_INNER_INIT, x_min, x_max, gsl_spl_fn_lna, gsl_spl_ac_lna);

			double k1_loss = k1_lnloss<-300?0.0:exp( k1_lnloss );
			double k2_loss = k2_lnloss<-300?0.0:exp( k2_lnloss );
			double k4_loss = k4_lnloss<-300?0.0:exp( k4_lnloss );

			double k1 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime,            gsl_spl_ac_q) * k1_loss;
			double k2 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime+0.5*diff_x, gsl_spl_ac_q) * k2_loss;
			double k4 = diff_x * gsl_spline_eval(gsl_spl_fn_q, x_prime+1.0*diff_x, gsl_spl_ac_q) * k4_loss;

			y += (1.0/6.0)*(k1+k4)+(2.0/3.0)*k2;
			x_prime += diff_x;
		}

		y *= exp( gsl_spline_eval(gsl_spl_fn_lnmivA, lower, gsl_spl_ac_lnmivA) );
	}

	return y;
}


double SolverAlgorithm::simple_integral_q(
	double lower, double upper, const int N_INTG_OUTER_PER_BIN, 
	double * x_ln, double x_min, double x_max,
	gsl_spline *gsl_spl_fn_lna, gsl_interp_accel *gsl_spl_ac_lna,
	gsl_spline *gsl_spl_fn_q, gsl_interp_accel *gsl_spl_ac_q,
	gsl_spline *gsl_spl_fn_lnmivA, gsl_interp_accel *gsl_spl_ac_lnmivA)
{

	double DX  = DELTA_X;
	double x = lower;
	double y = upper;

	int N = (int)((y-x)/DX); // number of grid points

	double a_vec = 0;
	double adx_cum_vec = 0; 
	double integral = 0;

	for(int i=0; i<N; i++)
	{
		double xprime = x + i * DX;
		double lna = gsl_spline_eval(gsl_spl_fn_lna, xprime, gsl_spl_ac_lna);

		// threshold for integral to be ignored
		if (lna*DX > -30)
		{
			a_vec = exp(lna);

			// cumulative vector (integral in Greens function)
			adx_cum_vec = adx_cum_vec + DX * a_vec;

			// outer integral
			double q = gsl_spline_eval(gsl_spl_fn_q, xprime, gsl_spl_ac_q);
			integral += DX * q * exp(adx_cum_vec);
		}
	}
	return integral * exp( gsl_spline_eval(gsl_spl_fn_lnmivA, x, gsl_spl_ac_lnmivA) );
}