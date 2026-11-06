#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "ode/ode.hpp"

int main() {
    using State = RK8::state_t;

    State state = {1.0};
    auto exponential = [](const State& y, double, State& derivative) {
        derivative[0] = y[0];
    };

    RK8 solver(state, exponential);
    double t = 0.0;
    const double step = 0.1;
    for (int i = 0; i < 10; ++i) {
        solver.Step(t, step);
        t += step;
    }

    const double error = std::abs(state[0] - std::exp(1.0));
    std::cout << std::setprecision(16)
              << "y' = y: numerical = " << state[0]
              << ", error = " << error << '\n';
    if (error > 1e-12) {
        return 1;
    }

    State timeDependentState = {0.0};
    auto timeDependent = [](const State&, double currentTime, State& derivative) {
        derivative[0] = currentTime;
    };
    RK8 timeDependentSolver(timeDependentState, timeDependent);
    t = 0.0;
    for (double h : {0.3, 0.3, 0.4}) {
        timeDependentSolver.Step(t, h);
        t += h;
    }

    const double timeDependentError = std::abs(timeDependentState[0] - 0.5);
    std::cout << "y' = t: numerical = " << timeDependentState[0]
              << ", error = " << timeDependentError << '\n';
    if (timeDependentError > 1e-12) {
        return 1;
    }

    auto rejectsStep = [&solver](double h) {
        try {
            solver.Step(0.0, h);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    if (!rejectsStep(0.0) || !rejectsStep(-1.0)
        || !rejectsStep(std::numeric_limits<double>::infinity())
        || !rejectsStep(std::numeric_limits<double>::quiet_NaN())) {
        std::cerr << "Invalid step validation failed\n";
        return 1;
    }

    bool rejectsDimensionChange = false;
    state.push_back(0.0);
    try {
        solver.Step(1.0, step);
    } catch (const std::logic_error&) {
        rejectsDimensionChange = true;
    }
    if (!rejectsDimensionChange) {
        std::cerr << "State dimension validation failed\n";
        return 1;
    }

    std::cout << "All RK8 tests passed\n";
    return 0;
}
