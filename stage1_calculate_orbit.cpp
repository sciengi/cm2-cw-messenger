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

#include <concepts>
#include <cassert>

/** 
 * @brief ... 
 * @details ...
 */
template <std::derived_from<IOdeSolver> OdeSolver>
class OrbitStateSequence {
public:
	using State = std::vector<double>;
	
private:
	State& m_state;
	double m_init_et;
	double m_current_et;
	double m_delta_sec;
	size_t m_end_step;
	OdeSolver m_solver;
	
		
private:
	/** 
	 * @brief Forward iterator for use in foreach loop.
	 * @warning Nested iteration over one object will break iterators, sequential iteration available. 
	 */
	class Iterator {
	private:
		OrbitStateSequence& m_seq;
		size_t m_current_step;
		
	public:
		Iterator(OrbitStateSequence& seq, size_t initial_step) 
		: m_seq(seq), m_current_step(initial_step) {}
		
		const State& operator*() const { return m_seq.m_state; }
		
		Iterator& operator++() {
			++m_current_step;
			m_seq.m_current_et = m_seq.m_init_et + m_current_step * m_seq.m_delta_sec;
			m_seq.m_solver.Step(m_seq.m_current_et, m_seq.m_delta_sec);
			return *this;
		}
		
		bool operator!=(const Iterator& other) const { return (*this).m_current_step != other.m_current_step; }
	};
	
public:
	/** 
	 * @brief ...
	 * @details ...
	 */
	OrbitStateSequence(State& initial_state, double initial_et, double delta, double hours)
	: m_state(initial_state), m_init_et(initial_et), m_current_et(initial_et), 
	  m_delta_sec(delta), m_end_step(hours * 3600 / delta),
	  m_solver(initial_state, messenger_model::Derivative) {
		
		assert(m_state.size() == messenger_model::STATE_LEN);
	  }

	double GetCurrentTime() const { return m_current_et; }
	  
	Iterator begin() {
		m_current_et = m_init_et;  // NOTICE
		return {*this, 0}; 
	}
	Iterator end()   { return {*this, m_end_step}; }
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
	OrbitStateSequence<RK8> orbit(state, INITIAL_ET, ET_STEP, RUN_HOURS);
	for (auto& current_state : orbit) {
		GetBodyState("MESSENGER", ref_state, "Mercury", orbit.GetCurrentTime());
		rms = RootMeanSquare(current_state, ref_state);
		std::cout << std::setprecision(16) << orbit.GetCurrentTime() << ' ' << state << ref_state << ' ' << rms << '\n';
	}
}
