
// TODO: add header or insert into `model.cpp`

#include <messenger/external/grav.h>
#include <math/matrix.hpp>


namespace MercuryRotationModel {

	// TODO: compute G_{lpq}, g(88/k), ... --> \omega
	
	// TODO: add constants 
	
	struct State {
		double alpha;
		double delta;
		double omega;
	};
	
	State ComputeState(double t) {
		
		// TODO: compute alpha, delta
		// TODO: compute omega...
		
	}	
}

enum class Axis { X, Y, Z };

/** @brief Writes rotation matrix around passed @p Axis into @p rotmat. */
template <Axis axis>
void GetRotationMatrixAround(double angle, Mat& rotmat) {
	if constexpr (axis == Axis::X) {
		// TODO:
		
	} else if constexpr (axis == Axis::Y) {
		// TODO:
		
	} else if constexpr (axis == Axis::Z) {
		// TODO:
		
	}
}

/** @brief Writes transform matrix between ICRF and Mercury frame at time @p t (since J2000) into @p transform. */
void GetTransformMatrixCf2Mf(double t, Mat& transform) {
		
	auto [alpha, delta, omega] = MercuryRotationModel::ComputeState(t);
	
	Mat tmp1(3, 3), tmp2(3, 3);
	
	GetRotationMatrixAround<Axis::Z>(omega, tmp2);	
	GetRotationMatrixAround<Axis::X>(delta, transform);
	matrix_ops::Product(tmp2, transform, tmp1);
	
	GetRotationMatrixAround<Axis::Z>(alpha, tmp2);
	matrix_ops::Product(tmp1, tmp2, transform);
}

// TODO: implement transpose operation in mat -> \tau-1

/** 
 * @brief Computes acceleration caused by Mercury gravitational potential.
 * @param[in] body_position Position of body in ICRF relative Mercury.
 * @param[out] body_acc Computed acceleration in ICRF relative Mercury.
 */
void ComputeMercuryGravitationalPotentialAcceleration(
	const std::vector<double>& body_position,
	std::vector<double>& body_acc
) {
	
	// TODO: cast body_position to MF
	// TODO: use SHTOOLS routines provided by MOS
	// TODO: cast acc_vector to ICRF and write it 
	
}
