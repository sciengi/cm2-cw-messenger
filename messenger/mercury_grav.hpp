#ifndef MERCURY_GRAVITATIONAL_POTENTIAL_HPP
#define MERCURY_GRAVITATIONAL_POTENTIAL_HPP

#include <vector>

/** 
 * @brief Computes acceleration caused by Mercury gravitational potential.
 * @param[in]  body_position Position of body in ICRF relative Mercury.
 * @param[out] body_acc Computed acceleration in ICRF relative Mercury.
 */
void ComputeMercuryGravitationalPotentialAcceleration(
	double t,
	const std::vector<double>& body_position,
	std::vector<double>& body_acc
);

#endif