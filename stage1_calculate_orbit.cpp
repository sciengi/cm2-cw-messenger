/**
 * @file  
 * @brief Stage 1: calculation part of MESSANGER orbit relative to Mercury.
 * @note  Program prints to stdout: rx, ry, rz, ux, uy, uz, RMS(model, reference)
 */

#include <iostream>
#include <iomanip>

#include <ode/ode.hpp>
#include <messenger/model.hpp>
using namespace messenger_model;
#include <math/vec_ops.hpp>
using vec_ops::RootMeanSquare;
#include <messenger/orbit.hpp>


template<typename T>
std::ostream& operator<<(std::ostream& stream, const std::vector<T>& data) {
	for (const T& v : data) stream << v << ' ';
	return stream;
}

int main() {
	
	const double INITIAL_ET = 354398178.186; // 2455646.83 JD
	const double ET_STEP    = 60.0; // sec
	const double RUN_HOURS  = 20.0;
	
	std::vector<double> state(STATE_LEN);
	GetBodyState("MESSENGER", state, "Mercury", INITIAL_ET);  

	double rms = 0.0;
	std::vector<double> ref_state(STATE_LEN);
	OrbitStateSequence<RK8> orbit(state, INITIAL_ET, ET_STEP, RUN_HOURS);
	for (auto& current_state : orbit) {
		GetBodyState("MESSENGER", ref_state, "Mercury", orbit.GetCurrentTime());
		rms = RootMeanSquare(current_state, ref_state);
		std::cout << std::setprecision(16) << orbit.GetCurrentTime() << ' ' << state << ref_state << ' ' << rms << '\n';
	}
}
