#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>

#include <interpolation/cubic_spline.hpp>


int main() {

	std::vector<double> x = { 0, M_PI / 6, M_PI / 4, M_PI / 3, M_PI / 2};  
	// TODO: move to generator with step pi/12
	std::vector<double> f(x.size());
	for (size_t i = 0; i < f.size(); ++i) f[i] = std::sin(x[i]);
	 
	for (size_t i = 0; i < x.size(); ++i) { std::cout << "(" << x[i] << ", " << f[i] << "), "; }
	std::cout << std::endl;
	
	CubicSplineInterpolant interp(x, f);
	
	const double interval_start = x.front(); // TODO: move to `linspace` generator
	const double interval_end   = x.back();
	const size_t count = 1000;
	const double step = (interval_end - interval_start) / count;
	double arg;
	std::cout << "step interpolant original" << '\n' << std::setprecision(8);
	for (size_t i = 0; i < count; ++i) {
		arg = interval_start + i * step;
		std::cout << arg << ' ' << interp(arg) << ' ' << std::sin(arg) << '\n';
	}
	std::cout.flush();
}
