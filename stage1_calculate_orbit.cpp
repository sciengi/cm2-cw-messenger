/**
 * @file  
 * @brief Stage 1: calculation part of MESSANGER orbit relative to Mercury.
 * @note  Program prints to stdout: rx, ry, rz, ux, uy, uz, RMS(model, reference)
 */

#include <iostream>
#include <vector>
#include <cmath>

#include <cspice/SpiceUsr.h>	

#include "ode/ode.hpp"


const char*  REF_KERNEL  = "eph/msgr_final.bsp"; 
const char*  BASE_KERNEL = "eph/de442t.bsp";
const double INITIAL_ET = 354398178.186; // 2455646.83 JD
const double ET_STEP    = 60.0; // sec
const double RUN_HOURS  = 20.0;
const size_t STATE_LEN  = 6;

/** 
 * @brief Wrapper for cspice spkezr_c function.
 * @note Suppose that cspice furnsh_c was called before.
 */
void GetBodyState(const char* target, std::vector<double>& state, const char* observer, double obs_et) {
	static double dummy_lt;
	// TODO: add interpolation here if SPK has gap
	spkezr_c(target, obs_et, "J2000", "NONE", observer, state.data(), &dummy_lt);
}


/** @brief Compute MESSENGER state vector derivative. */
void Derivative(const std::vector<double>& state, double t, std::vector<double>& derivative) {
	(void)t;
	(void)state;
	(void)derivative;
	
	// TODO: copy velocity from state to derivative
	// TODO: compute Newtonian accelerations
	// TODO: compute acceleration_MES^SSB by Einstein–Infeld–Hoffmann equation 
	// TODO: compute acceleration_MES^Mer
	// TODO: write it to derivative vector
	
	// RECOMENDATIONS:
	// - use static variables to store computed values or move this function to functional object
	
	// NOTE: EIH equations use Newtonian accelerations of bodies as approximation 
}

double RootMeanSquare(const std::vector<double>& a, const std::vector<double>& b) {
	// ASSERT: vectors have same sizes
	double sum = 0.0;
	for (size_t i = 0; i < a.size(); ++i) { sum += std::pow(a[i] - b[i], 2); }
	return std::sqrt(sum / a.size());
}

template<typename T>
std::ostream& operator<<(std::ostream& stream, const std::vector<T>& data) {
	for (const T& v : data) stream << v << ' ';
	return stream;
}

int main() {
	
	furnsh_c(REF_KERNEL);
	furnsh_c(BASE_KERNEL);
	
	std::vector<double> state(STATE_LEN);
	GetBodyState("MESSENGER", state, "Mercury", INITIAL_ET);
	// NOTICE: with furnished BASE_KERNEL can compute state_MES^SSB  

	RK8 solver{state, Derivative};
	
	double et = INITIAL_ET, rms = 0.0;
	std::vector<double> ref_state(STATE_LEN);
	for (size_t i = 0; i < RUN_HOURS * 60 * 60 / ET_STEP; ++i) {
		// WARNING:
		// - will be changed to [from; to] format
		// - will use solvers with adaptive step
		
		solver.Step(et, ET_STEP);
		et += ET_STEP;
	
		GetBodyState("MESSENGER", ref_state, "Mercury", et);
		rms = RootMeanSquare(state, ref_state); // Q: RMS full vectors or positions only?
		
		std::cout << et << ' ' << state << ref_state << ' ' << rms << '\n'; // FIXME: scientific notation lose precision
	}
	
	// TEST: |RMS| <= 1700m // TODO: later by python
}
