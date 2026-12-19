#include <cmath>
#include <stdexcept>

#include <cspice/SpiceUsr.h>

#include <messenger/model.hpp>
#include <math/vec_ops.hpp>
using namespace vec_ops;
#include <messenger/mercury_grav.hpp>


struct CelestialBody{
	const char* name;
	double mu;
};

std::vector<CelestialBody> bodies = {
	{"MERCURY",                 22031.868551},
    {"SUN",                  132712440041.279419},
    {"VENUS BARYCENTER",          324858.592000},
    {"EARTH",                     398600.435507},
    {"MOON",                        4902.800118},
    {"MARS BARYCENTER",            42828.375816},
    {"JUPITER BARYCENTER",     126712764.100000},
    {"SATURN BARYCENTER",       37940584.841800},
    {"URANUS BARYCENTER",        5794556.400000},
    {"NEPTUNE BARYCENTER",       6836527.100580}
};

enum class GravityModel {
    Newton,
    EIH
};

constexpr GravityModel MODEL = GravityModel::EIH;  // TODO: remove/hardcode/#ifdef/...

const double c = 299792.458;
const double one_div_c2 = 1 / (c * c);



void AddNewtonianAcceleration(const std::vector<double>& target_ssb, const std::vector<double>& source_ssb, double mu, std::vector<double>& acceleration){
	std::vector<double> d(3, 0.0);
	for(size_t j = 0; j < 3; j++){
		d[j] = source_ssb[j] - target_ssb[j];
	}

	double r_d = Dist(target_ssb, source_ssb);

	if (!std::isfinite(r_d) || r_d <= 0.0) {
		throw std::invalid_argument("Distance must be positive and finite");
	}

	double coeff = mu / (r_d * r_d * r_d);

	for(size_t j = 0; j < 3; j++){
		acceleration[j] += coeff * d[j];
	}
}

std::vector<double> ComputeNewtonAcceleration(const std::vector<double>& target_ssb, const int target_idx, const std::vector<std::vector<double>>& bodies_ssb){

	std::vector<double> body_accel_newton(3, 0);

	for(size_t i = 0; i < bodies.size(); i++){
		if (target_idx >= 0 && i == static_cast<size_t>(target_idx)) continue;
		AddNewtonianAcceleration(target_ssb, bodies_ssb[i], bodies[i].mu, body_accel_newton);
	}

	return body_accel_newton;
}

void ComputeNewtonJacobian(
    const std::vector<double>& messenger_ssb,
    const std::vector<std::vector<double>>& bodies_ssb,
    double G[3][3])
{
    for (size_t k = 0; k < bodies.size(); k++) {

        double mu = bodies[k].mu;

        double d[3];
		for(size_t i = 0; i < 3; i ++){
			d[i] = messenger_ssb[i] - bodies_ssb[k][i];
		}

		double d2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
		double r = std::sqrt(d2);
		double d3 = r * d2;
		double d5 = d3 * d2;

        for (size_t i = 0; i < 3; i++) {
            for (size_t j = 0; j < 3; j++) {

                double delta = (i == j) ? 1.0 : 0.0;

				G[i][j] += mu * (3.0 * d[i] * d[j] / d5 - delta / d3);

            }
        }
    }
}

void ComputeIsochronicDerivative(
    const std::vector<double>& state,
    const double G[3][3],
    std::vector<double>& derivative)
{
    double B[6][6] = {};

    for (size_t i = 0; i < 3; i++) {
        B[i][i + 3] = 1.0;
    }

    for (size_t i = 0; i < 3; i++) {
        for (size_t j = 0; j < 3; j++) {
            B[i + 3][j] = G[i][j];
        }
    }

    for (size_t i = 0; i < 6; i++) {
        for (size_t j = 0; j < 6; j++) {

            double sum = 0.0;

            for (size_t k = 0; k < 6; k++) {
                sum += B[i][k] * state[6 + 6*k + j];
            }

            derivative[6 + 6*i + j] = sum;
        }
    }
}

double ComputePotential(const std::vector<double>& target_ssb, int target_idx, const std::vector<std::vector<double>>& bodies_ssb){
	double potential = 0;

	for(size_t i = 0; i < bodies.size(); i++){
		if (target_idx >= 0 && i == static_cast<size_t>(target_idx)) continue;
		double dist = Dist(bodies_ssb[i], target_ssb);
		if (dist <= 0.0 || !std::isfinite(dist)){
			throw std::invalid_argument("Distance must be positive and finite");
		}
		potential += bodies[i].mu / dist;
	}

	return potential;
}

std::vector<double> ComputeEihAcceleration(const std::vector<double>& target_ssb, const double target_potential, const int target_idx, const std::vector<std::vector<double>>& bodies_ssb, const std::vector<std::vector<double>>& bodies_accel_newton, const std::vector<double>& bodies_potential){
	std::vector<double> target_eih_Q(bodies.size(), 0);
	std::vector<std::vector<double>> d_target_b(bodies.size(), std::vector<double>(3, 0));
	std::vector<double> r_target_b(bodies.size(), 0);
	double v_target_squared = DotProduct(target_ssb, target_ssb, 3, 3);
	for(size_t i = 0; i < bodies.size(); i++){
		if (target_idx >= 0 && i == static_cast<size_t>(target_idx))	continue;
		d_target_b[i] = AddVectors(bodies_ssb[i], target_ssb, 1);
		r_target_b[i] = Norm(d_target_b[i]);
		if (r_target_b[i] <= 0.0 || !std::isfinite(r_target_b[i])){
			throw std::invalid_argument("Distance must be positive and finite");
		}

		target_eih_Q[i] =  v_target_squared
							+ 2 * DotProduct(bodies_ssb[i], bodies_ssb[i], 3, 3)
							- 4 * DotProduct(target_ssb, bodies_ssb[i], 3, 3)
							- 4 * target_potential
							- bodies_potential[i]
							- 1.5 * std::pow(DotProduct(d_target_b[i], bodies_ssb[i], 0, 3) / r_target_b[i], 2)
							+ 0.5 * DotProduct(d_target_b[i], bodies_accel_newton[i]);
	}

	std::vector<double> a_target_eih_ssb(3, 0);
	for(size_t i = 0; i < bodies.size(); i++){
		if (target_idx >= 0 && i == static_cast<size_t>(target_idx)) continue;
		double coeff = bodies[i].mu / (r_target_b[i] * r_target_b[i] * r_target_b[i]);
		a_target_eih_ssb = AddVectors(a_target_eih_ssb, ScaleVector(d_target_b[i], coeff * (1 + target_eih_Q[i] * one_div_c2)));
		a_target_eih_ssb = AddVectors(a_target_eih_ssb, ScaleVector(AddVectors(target_ssb, bodies_ssb[i], 1, 3), one_div_c2 * coeff * DotProduct(AddVectors(ScaleVector(target_ssb, 4, 3), ScaleVector(bodies_ssb[i], 3, 3), 1), d_target_b[i])), 1);
		a_target_eih_ssb = AddVectors(a_target_eih_ssb, ScaleVector(bodies_accel_newton[i], 3.5 * one_div_c2 * bodies[i].mu / r_target_b[i]));
	}

	return a_target_eih_ssb;
}

namespace messenger_model {

void GetBodyState(const char* target, std::vector<double>& state, const char* observer, double obs_et) {
	static bool is_kernel_furnished_once = false; 
	
	if (!is_kernel_furnished_once) {	
		const char*  REF_KERNEL  = "eph/msgr_final.bsp"; 
		const char*  BASE_KERNEL = "eph/de442t.bsp";
		
		furnsh_c(REF_KERNEL);
		furnsh_c(BASE_KERNEL);
		
		is_kernel_furnished_once = true;	
	}
	
	double dummy_lt;
	// TODO: add interpolation here if SPK has gap
	spkezr_c(target, obs_et, "J2000", "NONE", observer, state.data(), &dummy_lt);
}

void Derivative(const std::vector<double>& state, double t, std::vector<double>& derivative) {

	std::vector<std::vector<double>> bodies_ssb(bodies.size(), std::vector<double>(STATE_LEN));
	for (size_t i = 0; i < bodies.size(); i++) {
    	GetBodyState(bodies[i].name, bodies_ssb[i], "SOLAR SYSTEM BARYCENTER", t);
	}

	std::vector<double> messenger_ssb(STATE_LEN);
	for (size_t i = 0; i < STATE_LEN; i++) {
		messenger_ssb[i] = state[i] + bodies_ssb[0][i];
	}

	std::vector<double> a_mess_rel(3, 0);
	if (MODEL == GravityModel::Newton) {
		std::vector<double> a_mess_N_ssb = ComputeNewtonAcceleration(messenger_ssb, -1, bodies_ssb);
		std::vector<double> a_merc_N_ssb = ComputeNewtonAcceleration(bodies_ssb[0], 0, bodies_ssb);
		a_mess_rel = AddVectors(a_mess_N_ssb, a_merc_N_ssb, 1);

	} else {
		std::vector<std::vector<double>> bodies_accel_newton(bodies.size(), std::vector<double>(3, 0.0));
		std::vector<double> bodies_potential(bodies.size(), 0);
		double messenger_potential = ComputePotential(messenger_ssb, -1, bodies_ssb);

		for(size_t i = 0; i < bodies.size(); i++){
			bodies_accel_newton[i] = ComputeNewtonAcceleration(bodies_ssb[i], i, bodies_ssb);
			bodies_potential[i] = ComputePotential(bodies_ssb[i], i, bodies_ssb);
		}
		
		std::vector<double> a_merc_eih_ssb = ComputeEihAcceleration(bodies_ssb[0], bodies_potential[0], 0, bodies_ssb, bodies_accel_newton, bodies_potential);
		std::vector<double> a_mess_eih_ssb = ComputeEihAcceleration(messenger_ssb, messenger_potential, -1, bodies_ssb, bodies_accel_newton, bodies_potential);
		a_mess_rel = AddVectors(a_mess_eih_ssb, a_merc_eih_ssb, 1);
	}

	
	std::vector<double> messenger_pos_rel_mercury_ssb(3);
	for (size_t i = 0; i < 3; ++i) messenger_pos_rel_mercury_ssb[i] = state[i];
	
	std::vector<double> a_mercury_grav_potential(3);
	ComputeMercuryGravitationalPotentialAcceleration(t, messenger_pos_rel_mercury_ssb, a_mercury_grav_potential);	
	
	a_mess_rel = AddVectors(a_mess_rel, a_mercury_grav_potential);	
	
	
	for(size_t i = 0; i < 6; i++){
		if (i < 3)	derivative[i] = state[i+3];
		else	derivative[i] = a_mess_rel[i - 3];
	}

	if (state.size() == 42) {
		double G[3][3] = {};

		ComputeNewtonJacobian(messenger_ssb,bodies_ssb, G);

		ComputeIsochronicDerivative(state, G, derivative);
	}
}

void DerivativeWithIsochronicPart(const std::vector<double>& state, double t, std::vector<double>& derivative)
{
    if (state.size() != 42 || derivative.size() != 42) {
        throw std::invalid_argument("Extended state must contain 42 elements");
    }

    Derivative(state, t, derivative);
}

void ExtendStateWithIsochronicPart(std::vector<double>& state){
	state.resize(42, 0);

	for(size_t i = 0; i < 6; i++){
		state[6 + 6*i + i] = 1.0;
	}

}

} // namespace messenger_model

