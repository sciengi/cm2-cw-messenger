#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>

#include <interpolation/cubic_spline.hpp>


int main() {

	std::vector<double> x = {
		0, M_PI / 2, M_PI, 4 * M_PI / 3, 5 * M_PI / 3, 2 * M_PI
	};
	
	std::vector<double> func_sin(x.size()); 
	for (size_t i = 0; i < func_sin.size(); ++i) func_sin[i] = std::sin(x[i]);
	
	std::vector<double> func_exp(x.size()); 
	for (size_t i = 0; i < func_exp.size(); ++i) func_exp[i] = std::exp(x[i]);
	
	CubicSplineInterpolant sin_interp(x, func_sin);
	CubicSplineInterpolant exp_interp(x, func_exp);
	
	const double interval_start = x.front(); // TODO: move to `linspace` generator
	const double interval_end   = x.back();
	const size_t count = 1000;
	const double step = (interval_end - interval_start) / count;
	double arg;
	std::cout << "arg sin sin_interp exp exp_interp" << '\n' << std::setprecision(8);
	for (size_t i = 0; i < count; ++i) {
		arg = interval_start + i * step;
		std::cout << arg << ' ' 
				  << std::sin(arg) << ' ' << sin_interp(arg) << ' '
				  << std::exp(arg) << ' ' << exp_interp(arg) << '\n';
	}
	std::cout.flush();
}
