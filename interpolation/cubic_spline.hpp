#ifndef CUBIC_SPLINE_HPP
#define CUBIC_SPLINE_HPP

#include <vector>
#include <span>

struct IInterpolant {
	virtual double operator()(double arg) = 0;
};

// TODO(extra): restore Piecewise Linear Interpolation and refactor module with "Template method pattern"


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
	void FindCoeffs(std::span<const double> x_val, std::span<const double> f_val);

	void PrepareCoeffs();
	
	/** @warning Suppose that IsInInterpolationInterval is true. */
	size_t FindIntervalOfPoint(double x);
	
	double ComputeCubicAtInterval(size_t interval_index, double x);
	
public:
	/** @warning Suppose that argument values sorted in ascending order. */
	CubicSplineInterpolant(std::span<const double> x_val, std::span<const double> f_val);
	
	double GetLeftBorder();
	double GetRightBorder();
	bool IsInInterpolationInteval(double x);
	
	/** 
	 * @brief 
	 */
	double operator()(double x);
};

#endif