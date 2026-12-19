#ifndef MESSENGER_ORBIT_HPP
#define MESSENGER_ORBIT_HPP

/** 
 * @file
 * @brief Routines to obtain Messenger orbit in some form.
 */

#include <vector>
#include <concepts>
#include <cassert>
#include <iostream>
#include <cmath>
#include <stdexcept>

#include <ode/ode.hpp>
#include <messenger/model.hpp>
#include <interpolation/cubic_spline.hpp>

/** @brief Messenger state sequence generator. */

template <std::derived_from<IOdeSolver> OdeSolver, auto ModelDerivative = messenger_model::Derivative>  // TODO: constrain Derivative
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
			m_seq.m_solver.Step(m_seq.m_current_et, m_seq.m_delta_sec);
			++m_current_step;
			m_seq.m_current_et = m_seq.m_init_et + m_current_step * m_seq.m_delta_sec;
			return *this;
		}
 		
 		bool operator!=(const Iterator& other) const { return (*this).m_current_step != other.m_current_step; }
 	};
 	
 public:
 	/** 
 	 * @brief 
	 * 
 	 * @param[in,out] initial_state Initial state for initial value problem and buffer to obtain result on iteration.
	 * @param[in] initial_et Time of @p initial_state.
	 * @param[in] delta Time step in seconds for ode solver.
	 * @param[in] hours Amount of hours to obtain orbit since @p initial_state.
 	 */
	OrbitStateSequence(State& initial_state, double initial_et, double delta, double hours)
	: m_state(initial_state), m_init_et(initial_et), m_current_et(initial_et), 
	 	  m_delta_sec(delta), m_end_step(hours * 3600 / delta),
	 	  m_solver(initial_state, ModelDerivative) {
	 		
			if constexpr (ModelDerivative == messenger_model::DerivativeWithIsochronicPart) {
                assert(m_state.size() == messenger_model::STATE_WITH_ISOCHRONIC_DERIVATIVES_LEN);
            } else {
                assert(m_state.size() == messenger_model::STATE_LEN);
            }
	}

	/** @brief Return current iteration state time (ET). */
 	double GetCurrentTime() const { return m_current_et; }
	
	Iterator begin() {
		m_current_et = m_init_et;  // NOTICE
		return {*this, 0}; 
	}
	
	Iterator end() { return {*this, m_end_step}; }
};

/** @brief Compute and interpolate messenger orbit in given time interval. */
template <auto ModelDerivative = messenger_model::Derivative>
BodyPosition ComputeMessengerOrbit(
    double initial_et,
    double step_seconds,
    double duration_hours
) {
    std::vector<double> messenger_state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState(
        "MESSENGER", messenger_state, "MERCURY", initial_et
    );

    if constexpr (ModelDerivative == messenger_model::DerivativeWithIsochronicPart)
        messenger_model::ExtendStateWithIsochronicPart(messenger_state);

    OrbitStateSequence<RK8, ModelDerivative> orbit(
        messenger_state, initial_et, step_seconds, duration_hours
    );

    std::vector<double> mercury_state(messenger_model::STATE_LEN);
    std::vector<double> times, x, y, z;
    
    for (const auto& state : orbit) {
        const double et = orbit.GetCurrentTime();

        messenger_model::GetBodyState(
            "MERCURY", mercury_state, "SOLAR SYSTEM BARYCENTER", et
        );

        times.push_back(et);
        x.push_back(mercury_state[0] + state[0]);
        y.push_back(mercury_state[1] + state[1]);
        z.push_back(mercury_state[2] + state[2]);
    }

    BodyPosition position;
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, x)
    );
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, y)
    );
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, z)
    );
    return position;
} 

struct ExtendedOrbit {
    BodyPosition position;
    CompositeInterpolant velocity;
    CompositeInterpolant isochronic;
};

inline ExtendedOrbit ComputeExtendedMessengerOrbit(
    const std::vector<double>& initial_state,
    double initial_et,
    double step_seconds,
    double duration_hours
) {
    if (initial_state.size() != messenger_model::STATE_LEN)
        throw std::invalid_argument("Initial state must contain six elements");
    if (!std::isfinite(initial_et) || !std::isfinite(step_seconds) ||
        !std::isfinite(duration_hours) || step_seconds <= 0 ||
        duration_hours * 3600 / step_seconds < 3)
        throw std::invalid_argument("Invalid orbit interval");
    std::vector<double> messenger_state = initial_state;
    messenger_model::ExtendStateWithIsochronicPart(messenger_state);

    OrbitStateSequence<RK8, messenger_model::DerivativeWithIsochronicPart> orbit(
        messenger_state, initial_et, step_seconds, duration_hours
    );

    std::vector<double> mercury_state(messenger_model::STATE_LEN);
    std::vector<double> times;
    std::vector<std::vector<double>> values(42);

    std::size_t step = 0;
    const std::size_t total_steps = duration_hours * 3600 / step_seconds;
    std::cerr << "Orbit integration: 0/" << total_steps << std::flush;
    for (const auto& state : orbit) {
        const double et = orbit.GetCurrentTime();
        messenger_model::GetBodyState(
            "MERCURY", mercury_state, "SOLAR SYSTEM BARYCENTER", et
        );
        times.push_back(et);
        for (size_t i = 0; i < 6; ++i) {
            values[i].push_back(mercury_state[i] + state[i]);
        }
        for (size_t i = 6; i < 42; ++i) {
            values[i].push_back(state[i]);
        }
        ++step;
        if (step % 50 == 0 || step == total_steps)
            std::cerr << "\rOrbit integration: " << step << "/" << total_steps << std::flush;
    }
    std::cerr << '\n';

    ExtendedOrbit result;
    for (size_t i = 0; i < 3; ++i) {
        result.position.components.push_back(
            std::make_unique<CubicSplineInterpolant>(times, values[i])
        );
    }
    for (size_t i = 3; i < 6; ++i) {
        result.velocity.components.push_back(
            std::make_unique<CubicSplineInterpolant>(times, values[i])
        );
    }
    for (size_t i = 6; i < 42; ++i) {
        result.isochronic.components.push_back(
            std::make_unique<CubicSplineInterpolant>(times, values[i])
        );
    }
    return result;
}

#endif
