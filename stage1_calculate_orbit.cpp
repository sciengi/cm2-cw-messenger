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


#include <cassert>

struct OrbitStateSequence {

	using State = std::vector<double>;
	
	double init;
	double et;
	double delta;
	size_t end_step;
	
	RK8 solver;
	State& state;
	
	/** ... */
	OrbitStateSequence(State& state, double init_et, double step_sec, double hours) 
	: state(state), init(init_et), et(init_et), delta(step_sec), end_step(hours * 3600 / step_sec), 
	  solver(state, messenger_model::Derivative) {
		assert(state.size() == messenger_model::STATE_LEN);
	}
	
	struct Iterator {
		
		OrbitStateSequence& generator;
		size_t current_step;
		
		Iterator(OrbitStateSequence& generator, size_t current_step) : generator(generator), current_step(current_step) {}
		
		State& operator*() { return generator.state; }
		
		Iterator& operator++() {
			++current_step;
			generator.et += generator.delta; 
			generator.solver.Step(generator.et, generator.delta);
			return *this;
		}
		
		bool operator!=(const Iterator& other) const { return (*this).current_step != other.current_step; }
	};
	
	Iterator begin() { return {*this, 0}; }
	
	Iterator end()   { return {*this, end_step}; }
};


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
	OrbitStateSequence orbit(state, INITIAL_ET, ET_STEP, RUN_HOURS);
	for (auto& current_state : orbit) {
		GetBodyState("MESSENGER", ref_state, "Mercury", orbit.et);
		rms = RootMeanSquare(current_state, ref_state);
		std::cout << std::setprecision(16) << orbit.et << ' ' << state << ref_state << ' ' << rms << '\n';
	}
}
