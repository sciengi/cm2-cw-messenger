#include <iostream>
#include <iomanip>
#include <limits>
#include <vector>
#include <cassert>
#include <cmath>
#include <algorithm>
#include <span>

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


/** @brief Cubic spline interpolation with natural boundary condition implementation. */
class CubicSplineInterpolant : public IInterpolant {
private:
	std::vector<double> m_x;
	std::vector<double> m_coeffs_mat;
	
private:
	/** 
	* @brief Find cubic splines coefficients.
	* @note Source of algorithm see []() 
	*/
	void FindCoeffs(std::span<const double> arg_val, std::span<const double> func_val) {
		m_x.assign(arg_val.begin(), arg_val.end());
		
		const size_t cubics_count = m_x.size() - 1;
		m_coeffs_mat.resize(4 * cubics_count);
		std::span<double> coeff_a{m_coeffs_mat.begin(), cubics_count};
		std::span<double> coeff_b{coeff_a.end(), cubics_count};
		std::span<double> coeff_c{coeff_b.end(), cubics_count};
		std::span<double> coeff_d{coeff_c.end(), cubics_count};
		
		std::vector<double> param_h(cubics_count);  // DEV: temporary memory, will be deleted
		std::vector<double> param_mu(cubics_count);
		std::vector<double> param_alpha(m_x.size());
		std::vector<double> param_l(m_x.size());
		std::vector<double> param_z(m_x.size());
		
		std::copy(func_val.begin(), func_val.end() - 1, coeff_a.begin());
		const double coeff_an = func_val.back();
		
		for (size_t i = 0; i < param_h.size() - 1; ++i) param_h[i] = arg_val[i + 1] - arg_val[i];
		
		// MATH: solving A * coeff_c = alpha
		for (size_t i = 1; i < param_alpha.size() - 1; ++i)
			param_alpha[i] = 3 / param_h[i]     * (param_alpha[i + 1] - param_alpha[i]) \
							-3 / param_h[i - 1] * (param_alpha[i]     - param_alpha[i - 1]);
							
		param_l[0] = 1; param_mu[0] = 0; param_z[0] = 0;
		for(size_t i = 1; i < cubics_count - 1; ++i) {
			param_l[i]  = 2 * (m_x[i + 1] - m_x[i - 1]) - param_h[i - 1] * param_mu[i - 1];
			param_mu[i] = param_h[i] / param_l[i];
			param_z[i]  = (param_alpha[i] - param_h[i - 1] * param_z[i - 1]) / param_l[i];
		}
		param_l.back() = 1; param_z.back() = 0; coeff_c.back() = 0;
		
		// DEV: bypass `j = n + 1`, because a_{n + 1} `fake` coefficient and defined as coeff_an
		{
			size_t j = cubics_count - 1;
			coeff_c[j] = param_z[j] - param_mu[j] * coeff_c[j + 1];
			coeff_b[j] = (coeff_an - coeff_a[j]) / param_h[j] \
					   - (param_h[j] / 3) * (coeff_c[j + 1] + 2 * coeff_c[j]);  // coeff_a[j + 1] -> coeff_an
			coeff_d[j] = (coeff_c[j + 1] - coeff_c[j]) / (3 * param_h[j]);			
		}

		for (size_t j = cubics_count - 2; j >= 0; --j) {
			coeff_c[j] = param_z[j] - param_mu[j] * coeff_c[j + 1];
			coeff_b[j] = (coeff_a[j + 1] - coeff_a[j]) / param_h[j] \
					   - (param_h[j] / 3) * (coeff_c[j + 1] + 2 * coeff_c[j]);
			coeff_d[j] = (coeff_c[j + 1] - coeff_c[j]) / (3 * param_h[j]); 
		}
	}

	void PrepareCoeffs() {
		const size_t cubics_count = m_x.size() - 1;
		const size_t coeff_count = 4;
		
		std::vector<double> res(m_coeffs_mat.size());  // Q: how to transpose non-square matrix in-place?
		for (size_t i = 0; i < cubics_count; ++i) {
			for (size_t j = 0; j < coeff_count; ++j) {
				res[i * coeff_count + j] = m_coeffs_mat[j * cubics_count + i];
			}
		}
		
		m_coeffs_mat = std::move(res);
	}
	
	/** @warning Suppose that IsInInterpolationInterval is true. */
	size_t FindIntervalOfPoint(double point) {
		size_t index;
		if (point == m_x.back()) {
			index = m_x.size() - 2;
		} else {
			auto it = std::upper_bound(m_x.begin(), m_x.end(), point);
			index = std::distance(m_x.begin(), it) - 1;
		}
		
		return index;
	}
	
	double ComputeCubicAtInterval(size_t interval_index, double arg) {
		double diff = arg - m_x[interval_index];
		std::span<const double, 4> coeffs(m_coeffs_mat.begin() + interval_index * 4, 4);
		return coeffs[0] + diff * (coeffs[1] + diff * (coeffs[2] + diff * coeffs[3]));  // MATH: Horner's scheme
	}
	
public:
	/** @warning Suppose that argument values sorted in ascending order. */
	CubicSplineInterpolant(std::span<const double> arg_val, std::span<const double> f_val) {
		FindCoeffs(arg_val, f_val);
		PrepareCoeffs();
	}
	
	double GetLeftBorder()  { return m_x.front(); }
	double GetRightBorder() { return m_x.back();  }
	bool IsInInterpolationInteval(double x) { return x >= GetLeftBorder() && x <= GetRightBorder(); }
	
	/** 
	 * @brief 
	 */
	double operator()(double arg) {
		if (IsInInterpolationInteval(arg)) {
			return ComputeCubicAtInterval(FindIntervalOfPoint(arg), arg);
		}
		
		return std::numeric_limits<double>::quiet_NaN(); // DEV: maybe throw exception (or assert)?
	}
};

int main() {

	std::vector<double> x = { 0, M_PI / 6, M_PI / 4, M_PI / 3, M_PI / 2};  // TODO: move to generator with step pi/12
	std::vector<double> f(x.size());
	for (size_t i = 0; i < f.size(); ++i) f[i] = std::sin(x[i]);
	
	PiecewiseLinearInterpolant interp{x, f};
	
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
