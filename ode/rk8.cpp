#include "ode.hpp"
#include "dp8_coefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

RK8::RK8(state_t& state, derivative_f derivative)
    : state_(state),
      derivative_(std::move(derivative)),
      dimension_(state.size()),
      stageDerivatives_(dp8::stageCount, state_t(dimension_)),
      tempState_(dimension_) {
    if (dimension_ == 0) {
        throw std::invalid_argument("State must not be empty");
    }
    if (!derivative_) {
        throw std::invalid_argument("Derivative function must be provided");
    }
}

void RK8::UpdateTempState(std::size_t stage, double step) {
    std::copy(state_.begin(), state_.end(), tempState_.begin());
    for (std::size_t j = 0; j < stage; ++j) {
        const double coeff = step * dp8::a[stage][j];
        for (std::size_t component = 0; component < dimension_; ++component) {
            tempState_[component] += coeff * stageDerivatives_[j][component];
        }
    }
}

void RK8::Step(double t, double step) {
    if (!std::isfinite(t)) {
        throw std::invalid_argument("Current time must be finite");
    }
    if (!std::isfinite(step) || step <= 0.0) {
        throw std::invalid_argument("Step must be finite and positive");
    }
    if (state_.size() != dimension_) {
        throw std::logic_error("State dimension changed after solver construction");
    }

    for (std::size_t i = 0; i < dp8::stageCount; ++i) {
        UpdateTempState(i, step);
        derivative_(tempState_, t + dp8::c[i] * step, stageDerivatives_[i]);
        if (stageDerivatives_[i].size() != dimension_) {
            throw std::logic_error("Derivative dimension mismatch");
        }
    }

    for (std::size_t component = 0; component < dimension_; ++component) {
        double increment = 0.0;
        for (std::size_t i = 0; i < dp8::stageCount; ++i) {
            increment += dp8::b[i] * stageDerivatives_[i][component];
        }
        state_[component] += step * increment;
    }
}

// TODO: add state variable as RK8 private members
// TODO: move state& from RK8 constructor to .Step like Mat in GetIsochonicDerivative (i.e they are "getters")
// TODO: fix in stages code
// TODO: in .Step write current state into passed state&, in it compute isochronic derivatives too 
// TODO: in .GetIsochonicDerivative write matrix into passed Mat& 

void RK8::GetIsochronicDerivative(Mat& result) {
	
	// ASSUME that result is 6x6 matrix
	// Make isochonic derivative part of a state (to compute)
	// Here write it into 
	
	// SUPPOSED USAGE:
	// construct RK
	// construct mat
	// loop
	// 		.Step(...)
	// 		.GetIsochonicDerivative(mat)
	// ...
	
}

