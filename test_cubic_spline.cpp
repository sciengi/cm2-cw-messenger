#include <iostream>
#include <iomanip>
#include <vector>
#include <cassert>
#include <cmath>
#include <algorithm>

struct IInterpolant {
	virtual double operator()(double arg) = 0;
};

class PiecewiseLinearInterpolant : public IInterpolant {
private: 
	std::vector<double> m_arg_val;
	std::vector<double> m_func_val;
	
private:
	std::tuple<double, double, double, double> GetIntervalData(double point) {
		size_t index;
		if (point == m_arg_val.back()) {
			index = m_arg_val.size() - 2;
		} else {
			auto it = std::upper_bound(m_arg_val.begin(), m_arg_val.end(), point);
			index = std::distance(m_arg_val.begin(), it) - 1;
		}
		return std::tie(m_arg_val[index], m_arg_val[index + 1], m_func_val[index], m_func_val[index + 1]);
	}
	
public:
	PiecewiseLinearInterpolant(const std::vector<double>& arg_val, const std::vector<double>& func_val) 
	: m_arg_val(arg_val), m_func_val(func_val) {
		assert(arg_val.size() == func_val.size());
		assert(arg_val.size() != 0);
	}

	double operator()(double arg) override {
		assert(arg >= m_arg_val.front() && arg <= m_arg_val.back());  // Q: change to return NaN?
		auto [arg0, arg1, func0, func1] = GetIntervalData(arg);
		return func1 + (func1 - func0) / (arg1 - arg0) * (arg - arg1); // Q: pre-compute coefficients?
	};
};


int main() {

	std::vector<double> x = { 0, M_PI / 6, M_PI / 4, M_PI / 3, M_PI / 2};
	std::vector<double> f(x.size());
	for (size_t i = 0; i < f.size(); ++i) f[i] = std::sin(x[i]);
	
	PiecewiseLinearInterpolant interp{x, f};
	
	const double interval_start = x.front();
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
