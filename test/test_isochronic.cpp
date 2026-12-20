
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <vector>

#include <messenger/orbit.hpp>

	
constexpr double initial_et = 354398178.186;
constexpr double step = 60.0;
constexpr double hours = 20.0;

std::vector<double> StateAt(const ExtendedOrbit& orbit, double t) {
    std::vector<double> r(3), v(3);
    orbit.position(t, r);
    orbit.velocity(t, v);
    r.insert(r.end(), v.begin(), v.end());
    return r;
}


int main() {
    std::vector<double> beta(6);
    messenger_model::GetBodyState("MESSENGER", beta, "MERCURY", initial_et);
	
    auto nominal = ComputeExtendedMessengerOrbit(beta, initial_et, step, hours);
    std::vector<double> phi(36);
    nominal.isochronic(initial_et, phi);
	
	std::cout << std::scientific << std::setprecision(8);
	std::cout << "Phi(t0):\n";
    bool ok = true;
    double identity_error = 0.0;
    for (size_t i = 0; i < 6; ++i) {
        for (size_t j = 0; j < 6; ++j) {
            double x = phi[6*i+j];
            ok &= std::isfinite(x);
            identity_error = std::max(identity_error, std::abs(x - (i == j ? 1.0 : 0.0)));
            std::cout << x << ' ';
        }
        std::cout << '\n';
    }
    ok &= identity_error <= 1e-12;
    std::cout << "Identity max error: " << identity_error << '\n';  // NOTE: must pass cuz its grid point of interpolation

    // Last sample is one step before the nominal end of the interval.
    const std::vector<double> offsets = {600.0, 3600.0, 21600.0, 43200.0, 71940.0};
    std::vector<std::vector<double>> matrices(offsets.size(), std::vector<double>(36));
    for (size_t n = 0; n < offsets.size(); ++n) {
        nominal.isochronic(initial_et + offsets[n], matrices[n]);
        for (double x : matrices[n]) ok &= std::isfinite(x);  // NOTE: cubic interpolation must be finite
    }
	
    std::cout << "offset_s,row,col,phi,finite_difference,abs_error,scaled_error\n";
    for (size_t j = 0; j < 6; ++j) {
        // Position perturbation: 10 m; velocity perturbation: 1 mm/s.
        const double eps = j < 3 ? 1e-2 : 1e-6;
        auto plus = beta, minus = beta;
        plus[j] += eps;
        minus[j] -= eps;
        auto op = ComputeExtendedMessengerOrbit(plus, initial_et, step, hours);
        auto om = ComputeExtendedMessengerOrbit(minus, initial_et, step, hours);
        for (size_t n = 0; n < offsets.size(); ++n) {
            const double t = initial_et + offsets[n];
            auto xp = StateAt(op, t), xm = StateAt(om, t);
            for (size_t i = 0; i < 6; ++i) {
                const double fd = (xp[i] - xm[i]) / (plus[j] - minus[j]);
                const double a = matrices[n][6*i+j];
                const double err = std::abs(a - fd);
                const double scaled = err / std::max({1.0, std::abs(a), std::abs(fd)});
                ok &= std::isfinite(fd) && std::isfinite(err);
                std::cout << offsets[n] << ',' << i << ',' << j << ',' << a << ','
                          << fd << ',' << err << ',' << scaled << '\n';
            }
        }
    }
	
    std::cout << "Identity and finite-value checks: " << (ok ? "PASS" : "FAIL") << '\n';
    // std::cout << "Finite-difference agreement requires separate assessment.\n"; // TODO: ???
    return ok ? 0 : 1;
}
