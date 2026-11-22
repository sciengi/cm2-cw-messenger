/**
 * @file  
 * @brief Stage 1: calculation part of MESSANGER orbit relative to Mercury.
 * @note  Program prints to stdout: rx, ry, rz, ux, uy, uz, RMS(model, reference)
 */

#include <iostream>
#include <iomanip>

#include <cspice/SpiceUsr.h>

#include <ode/ode.hpp>
#include <messenger/model.hpp>
using namespace messenger_model;
#include <math/vec_ops.hpp>
using vec_ops::RootMeanSquare;



const char*  REF_KERNEL  = "eph/msgr_final.bsp"; 
const char*  BASE_KERNEL = "eph/de442t.bsp";

const double INITIAL_ET = 354398178.186; // 2455646.83 JD
const double ET_STEP    = 60.0; // sec
const double RUN_HOURS  = 20.0;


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
		
		solver.Step(et, ET_STEP);
		et += ET_STEP;
	
		GetBodyState("MESSENGER", ref_state, "Mercury", et);
		rms = RootMeanSquare(state, ref_state);

		std::cout << std::setprecision(16) << et << ' ' << state << ref_state << ' ' << rms << '\n';
	}
}




