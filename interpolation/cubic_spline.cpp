#include <interpolation/cubic_spline.hpp>

#include <algorithm>
#include <cassert>
#include <limits>


void CubicSplineInterpolant::FindCoeffs(std::span<const double> x_val, std::span<const double> f_val) {
	m_x.assign(x_val.begin(), x_val.end());
	
	const size_t cubics_count = m_x.size() - 1;
	m_coeffs_mat.resize(4 * cubics_count);
	std::span<double> coeff_a{m_coeffs_mat.begin(), cubics_count};
	std::span<double> coeff_b{coeff_a.end(), cubics_count};
	std::span<double> coeff_c{coeff_b.end(), cubics_count};
	std::span<double> coeff_d{coeff_c.end(), cubics_count};
	
	std::vector<double> param_h(cubics_count);  // DEV: temporary memory, will be deleted
	std::vector<double> param_mu(cubics_count);
	std::vector<double> param_alpha(cubics_count);
	std::vector<double> param_l(m_x.size());
	std::vector<double> param_z(m_x.size());
	
	std::copy(f_val.begin(), f_val.end() - 1, coeff_a.begin());
	const double coeff_an = f_val.back();
	
	for (size_t i = 0; i < param_h.size(); ++i) param_h[i] = m_x[i + 1] - m_x[i];
	
	// MATH: solving A * coeff_c = alpha
	for (size_t i = 1; i < param_alpha.size() - 1; ++i)
		param_alpha[i] = 3 / param_h[i]     * (coeff_a[i + 1] - coeff_a[i]) \
						-3 / param_h[i - 1] * (coeff_a[i]     - coeff_a[i - 1]);
	// DEV: bypass `j = n - 1`, because `j + 1 = n - 1 + 1 = n`, 
	// a_{n} and c_{n} are `fake` coefficients for computation notation
	// Q: maybe add them to vectors?
	{
		size_t i = param_alpha.size() - 1;
		param_alpha[i] = 3 / param_h[i]     * (coeff_an   - coeff_a[i]) \
						-3 / param_h[i - 1] * (coeff_a[i] - coeff_a[i - 1]);
	}
						
	param_l[0] = 1; param_mu[0] = 0; param_z[0] = 0;
	for(size_t i = 1; i < cubics_count; ++i) {
		param_l[i]  = 2 * (m_x[i + 1] - m_x[i - 1]) - param_h[i - 1] * param_mu[i - 1];
		param_mu[i] = param_h[i] / param_l[i];
		param_z[i]  = (param_alpha[i] - param_h[i - 1] * param_z[i - 1]) / param_l[i];
	}
	param_l.back() = 1; param_z.back() = 0; const double coeff_cn = 0;
	
	{
		size_t j = cubics_count - 1;
		coeff_c[j] = param_z[j]; /* - param_mu[j] * coeff_cn; // = 0 */
		coeff_b[j] = (coeff_an - coeff_a[j]) / param_h[j] \
				   - (param_h[j] / 3) * (coeff_cn + 2 * coeff_c[j]);
		coeff_d[j] = (coeff_cn - coeff_c[j]) / (3 * param_h[j]);			
	}

	for (ptrdiff_t j = cubics_count - 2; j >= 0; --j) {
		coeff_c[j] = param_z[j] - param_mu[j] * coeff_c[j + 1];
		coeff_b[j] = (coeff_a[j + 1] - coeff_a[j]) / param_h[j] \
				   - (param_h[j] / 3) * (coeff_c[j + 1] + 2 * coeff_c[j]);
		coeff_d[j] = (coeff_c[j + 1] - coeff_c[j]) / (3 * param_h[j]); 
	}
}

void CubicSplineInterpolant::PrepareCoeffs() {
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

size_t CubicSplineInterpolant::FindIntervalOfPoint(double x) {
	size_t index;
	if (x == m_x.back()) {
		index = m_x.size() - 2;
	} else {
		auto it = std::upper_bound(m_x.begin(), m_x.end(), x);
		index = std::distance(m_x.begin(), it) - 1;
	}
	
	return index;
}

double CubicSplineInterpolant::ComputeCubicAtInterval(size_t interval_index, double x) {
	double diff = x - m_x[interval_index];
	std::span<const double, 4> coeffs(m_coeffs_mat.begin() + interval_index * 4, 4);
	return coeffs[0] + diff * (coeffs[1] + diff * (coeffs[2] + diff * coeffs[3]));  // MATH: Horner's scheme
}


CubicSplineInterpolant::CubicSplineInterpolant(std::span<const double> x_val, std::span<const double> f_val) {
	assert(x_val.size() >= 3);
	FindCoeffs(x_val, f_val);
	
	for (size_t i = 0; i + 1 < x_val.size(); ++i) {
	        if (!(x_val[i] < x_val[i + 1])) {
	            throw std::invalid_argument("CubicSpline: x must be strictly increasing");
	        }
	        if (!std::isfinite(x_val[i]) || !std::isfinite(f_val[i])) {
	            throw std::invalid_argument("CubicSpline: non-finite input");
	        }
	    }
    if (!std::isfinite(x_val.back()) || !std::isfinite(f_val.back())) {
        throw std::invalid_argument("CubicSpline: non-finite input");
    }
	
	PrepareCoeffs();
}

double CubicSplineInterpolant::GetLeftBorder()  { return m_x.front(); }
double CubicSplineInterpolant::GetRightBorder() { return m_x.back();  }
bool CubicSplineInterpolant::IsInInterpolationInteval(double x) { return x >= GetLeftBorder() && x <= GetRightBorder(); }

/** 
 * @brief 
 */
double CubicSplineInterpolant::operator()(double x) {
	if (IsInInterpolationInteval(x)) {
		return ComputeCubicAtInterval(FindIntervalOfPoint(x), x);
	}
	
	assert(false && "CubicSplineInterpolant::operator(): x not in interval...");
	return std::numeric_limits<double>::quiet_NaN(); // DEV: maybe throw exception (or assert)?
}

void CompositeInterpolant::operator()(
    double t,
    std::vector<double>& res
) const {
    res.resize(components.size());

    for (std::size_t i = 0; i < components.size(); ++i) {
        res[i] = (*components[i])(t);
    }
}