#include <cmath>
#include <stdexcept>

#include <math/vec_ops.hpp>


namespace vec_ops {

double Dist(const std::vector<double>& state1, const std::vector<double>& state2) {
	return std::sqrt((state1[0] - state2[0]) * (state1[0] - state2[0]) + (state1[1] - state2[1]) * (state1[1] - state2[1]) + (state1[2] - state2[2]) * (state1[2] - state2[2]));
}

double Norm(const std::vector<double>& v) {
	double res = 0.0;
	for(size_t i = 0; i < v.size(); i++){
		res += v[i] * v[i];
	}
	return std::sqrt(res);
}

double RootMeanSquare(const std::vector<double>& a, const std::vector<double>& b) {
	// ASSERT: vectors have same sizes
	double sum = 0.0;
	for (size_t i = 0; i < 3; ++i) { sum += (a[i] - b[i]) * (a[i] - b[i]); }
	return std::sqrt(sum / 3);
}

std::vector<double> ScaleVector(const std::vector<double>& v, const double c, const size_t offset) {
	std::vector<double> res(3, 0);
	if (3 + offset > v.size()){
		throw std::invalid_argument("Offset must be less than 4");
	}

	for(size_t i = 0; i < 3; i++){
		res[i] = v[i + offset] * c;
	}

	return res;
}

std::vector<double> AddVectors(const std::vector<double>& v1, const std::vector<double> &v2, const int sign, const size_t offset) {
	if (v1.size() != v2.size() || offset + 3 > v1.size()){
		throw std::invalid_argument("Incorrect vector dimensions");
	}

	std::vector<double> res(3, 0);
	int koeff = (1 - 2 * sign);
	for(size_t i = 0; i < 3; i++){
		res[i] = v1[offset + i] + koeff * v2[offset + i];
	}

	return res;
}

double DotProduct(const std::vector<double>& state1, const std::vector<double>& state2, size_t offset1, size_t offset2) {
	if (offset1 + 3 > state1.size() || offset2 + 3 > state2.size()){
		throw std::invalid_argument("Wrong offsets");
	}
	return state1[offset1 + 0] * state2[offset2 + 0] + state1[offset1 + 1] * state2[offset2 + 1] + state1[offset1 + 2] * state2[offset2 + 2];
}

} // namespace vec_ops
