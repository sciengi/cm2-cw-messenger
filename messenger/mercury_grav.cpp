
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <messenger/external/grav.h>
#include <math/matrix.hpp>

namespace MercuryRotationModel {

	const double alpha0 = 4.9043931750;         // rad (281.001030°)
	const double alpha1 = -1.814484057705e-13;  // rad/s (−0.032808°/c)
	
	const double delta0 = 1.0719026868;         // rad (61.41550°)
	const double delta1 = -2.680357088899e-14;  // rad/s (−0.0048464°/c) 
	
	const double omega0 = 5.7516784447;         // rad (329.5469°)
	const double omega1 = 1.240012497302e-6;    // rad/s (6.1385025°/d)
	
	const double n0     = 8.266748870983e-7;    // rad/s (4.09233445°/d)
	const double t0     = 3.690301248000e+6;    // s (TDB from J2000)
	
	const double g88_fraqtions[] = {
		 std::nan(""),  // TIP: dummy for indexing from 1
		 0.0001866532672272,
		 0.0000473128701428,
		-0.0000070428081559,
		 0.0000026207804833,
		 0.0000085672959642,
		
	// TASK: read 8 page article, change coeffs, try again report by letter, do stage4
	// VR: same result
		  
	// NOTE: 0.0000155296537314 = e ** 7, assumed error o(e**7)
	};
	// TIP: pre-computed in `mercury_grav_g88_precomputation.py`
	
	struct State {
		double alpha;
		double delta;
		double omega;
	};
	
	/** @brief */
	State ComputeState(double t) {
		
		double libration = 0.0;
		for (int k = 1; k <= 5; ++k)
			libration += g88_fraqtions[k] * std::sin(k * n0 * (t + t0));
		
		return {
			.alpha = alpha0 + alpha1 * t,
			.delta = delta0 + delta1 * t,
			.omega = omega0 + omega1 * t + libration
		};
	}	
}

enum class Axis { X, Y, Z };

/** @brief Writes rotation matrix around passed @p Axis into @p rotmat. */
template <Axis axis>
void GetRotationMatrixAround(double angle, Mat& rotmat) {
	
	using std::sin, std::cos;
	
	if constexpr (axis == Axis::X) {
		rotmat = Mat(3, {
			1,          0,            0,
			0, cos(angle), -sin(angle),
			0, sin(angle),  cos(angle),
		});
		
	} else if constexpr (axis == Axis::Y) {
		rotmat = Mat(3, {
			 cos(angle), 0, sin(angle),
			          0, 1,          0,
			-sin(angle), 0, cos(angle),
		});
		
	} else if constexpr (axis == Axis::Z) {
		rotmat = Mat(3, {
			cos(angle), -sin(angle), 0,
			sin(angle),  cos(angle), 0,
			         0,           0, 1
		});	
	}
	
	// FIXME: accessing a `private` field
	// TODO: move to matrix module
} 

/** @brief Writes transform matrix between ICRF and Mercury frame at time @p t (since J2000) into @p transform. */
void GetTransformMatrixCf2Mf(double t, Mat& transform) {
	
	// WARN: `transform` must be 3x3
	
	auto [alpha, delta, omega] = MercuryRotationModel::ComputeState(t);
	
	Mat tmp1(3, 3), tmp2(3, 3);
	
	GetRotationMatrixAround<Axis::Z>(-omega, tmp2);	
	GetRotationMatrixAround<Axis::X>(delta - std::numbers::pi / 2, transform);
	matrix_ops::Product(tmp2, transform, tmp1);
	
	GetRotationMatrixAround<Axis::Z>(-alpha - std::numbers::pi / 2, tmp2);
	matrix_ops::Product(tmp1, tmp2, transform);
}

void ComputeMercuryGravitationalPotentialAcceleration(
	double t,
	const std::vector<double>& body_position,
	std::vector<double>& body_acc
) {
	Mat Cf2Mf(3, 3);
	GetTransformMatrixCf2Mf(t, Cf2Mf);
	
	std::vector<double> body_in_mf(3);
	matrix_ops::Product(Cf2Mf, body_position, body_in_mf);
	
	static bool grav_is_loaded = false;  // TODO: refactor
	static ShGrav grav_descriptor;
	if (!grav_is_loaded) {
		const int lmax = 160;
		// const double gm = 4.912500194800129e-11; // au^3 / days^2
		// const double r0 = 1.631039257833501e-05; // au
		const double gm = 22031.868551;  // km^3 / s^2
		const double r0 = 2440.0;        // km
		// WARN: type miss in letter?
		grav_descriptor = shGravCreate(lmax, gm, r0);
		if (shGravLoadCoefficients(grav_descriptor, "./eph/HgM009.sha") != 1)
			throw std::runtime_error("Cannot load Mercury gravity coefficients");
		shGravSetCoefficientC(grav_descriptor, 0, 0, 0.0);
		grav_is_loaded = true;
	}
	
	std::vector<double> harmonics_grad_body_fixed_mercurian(3);
	shGravCalculate(grav_descriptor, body_in_mf[0], body_in_mf[1], body_in_mf[2], harmonics_grad_body_fixed_mercurian.data());
	
	body_acc.resize(3);
	matrix_ops::Product(TransposeMatView(Cf2Mf), harmonics_grad_body_fixed_mercurian, body_acc);
}
