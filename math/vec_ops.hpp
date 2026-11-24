#ifndef MATH_VEC_OPS_HPP
#define MATH_VEC_OPS_HPP

#include <vector>

namespace vec_ops {
	
	double Dist(const std::vector<double>& state1, const std::vector<double>& state2);
	
	double Norm(const std::vector<double>& v);
	
	double RootMeanSquare(const std::vector<double>& a, const std::vector<double>& b);
	
	std::vector<double> ScaleVector(const std::vector<double>& v, const double c, const size_t offset = 0);
	
	std::vector<double> AddVectors(const std::vector<double>& v1, const std::vector<double> &v2, const int sign = 0, const size_t offset = 0);
	
	double DotProduct(const std::vector<double>& state1, const std::vector<double>& state2, size_t offset1 = 0, size_t offset2 = 0);
	
}

#endif