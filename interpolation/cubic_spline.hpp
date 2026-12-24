#ifndef CUBIC_SPLINE_HPP
#define CUBIC_SPLINE_HPP

#include <vector>
#include <span>
#include <memory>
#include <cmath>

struct IInterpolant {
	virtual ~IInterpolant() = default;
	virtual double operator()(double x) = 0;
};

// TODO(extra): restore Piecewise Linear Interpolation and refactor module with "Template method pattern"
// TODO: check incremental cubic spline build

/** @brief Implementation of the Cubic spline interpolation with natural boundary condition. */
class CubicSplineInterpolant : public IInterpolant {
public:
	/** @warning Suppose that argument values sorted in ascending order. */
	CubicSplineInterpolant(std::span<const double> x_val, std::span<const double> f_val);
	
	double GetLeftBorder();
	
	double GetRightBorder();
	
	bool IsInInterpolationInteval(double x);
	
	/** @brief Computes interpolant at given point `x`, if `x` not in interpolation interval, returns NaN. */
	double operator()(double x);
	
private:
	std::vector<double> m_x;
	std::vector<double> m_coeffs_mat;
	
private:
	/** 
	* @brief Finds cubic spline coefficients.
	* @note Pseudocode of algorithm see "Numerical Analysis, Richard L. Burden and J. Douglas Faires", p. 147 
	*/
	void FindCoeffs(std::span<const double> x_val, std::span<const double> f_val);

	/** @brief Transpose `m_coeffs_mat`. */
	void PrepareCoeffs();
	
	/** @warning Suppose that IsInInterpolationInterval is true. */
	size_t FindIntervalOfPoint(double x);
	
	double ComputeCubicAtInterval(size_t interval_index, double x);
};

// TODO: implement CompositeInterpolant as "Composite" pattern

/** @brief Owns several interpolants which should be interpreted as a single whole. */
struct CompositeInterpolant {
	std::vector<std::unique_ptr<IInterpolant>> components;
	
	void operator()(double t, std::vector<double>& res) const;
	
	size_t Size() const;
	
	size_t GetLeastLeftBorder() const;
	
	size_t GetLeastRightBorder() const;
	
	bool IsInInterpolationInteval(double x) const;
	
	// TODO: 
	// - check smart pointers for this class
	// - what about mutability of concrete object?
};

using BodyPosition = CompositeInterpolant;

#endif