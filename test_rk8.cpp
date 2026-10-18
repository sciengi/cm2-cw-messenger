#include <iostream>
#include <iomanip>
#include <cmath>

#include "ode/ode.hpp"

int main() {
    using State = RK8::state_t;

    State state = {1.0};

    // Правая часть уравнения y' = y
    auto derivative = [](const State& y, double t, State& dydt) {
        (void)t; // В данном уравнении время явно не используется
        dydt[0] = y[0];
    };

    double h = 0.1;
    double t = 0.0;

    RK8 solver(state, derivative, h);

    for (int i = 0; i < 10; ++i) {
        solver.Step(t);
        t += h;
    }

    double exact = std::exp(1.0);
    double error = std::abs(state[0] - exact);

    std::cout << std::setprecision(16);

    std::cout << "Numerical: " << state[0] << '\n';
    std::cout << "Exact:     " << exact << '\n';
    std::cout << "Error:     " << error << '\n';

    return 0;
}