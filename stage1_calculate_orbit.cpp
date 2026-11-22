/**
 * @file  
 * @brief Stage 1: calculation part of MESSANGER orbit relative to Mercury.
 * @note  Program prints to stdout: rx, ry, rz, ux, uy, uz, RMS(model, reference)
 */

#include <iostream>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <iomanip>
#include <cspice/SpiceUsr.h>	

#include "ode/ode.hpp"

struct CelestialBody{
	const char* name;
	double mu;
};

const std::vector<CelestialBody> bodies = {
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

constexpr GravityModel MODEL = GravityModel::Newton;

const char*  REF_KERNEL  = "eph/msgr_final.bsp"; 
const char*  BASE_KERNEL = "eph/de442t.bsp";
const double c = 299792.458;
const double one_div_c2 = 1 / (c * c);
const double INITIAL_ET = 354398178.186; // 2455646.83 JD
const double ET_STEP    = 60.0; // sec
const double RUN_HOURS  = 20.0;
const size_t STATE_LEN  = 6;

/** 
 * @brief Wrapper for cspice spkezr_c function.
 * @note Suppose that cspice furnsh_c was called before.
 */
void GetBodyState(const char* target, std::vector<double>& state, const char* observer, double obs_et) {
	double dummy_lt;
	// TODO: add interpolation here if SPK has gap
	spkezr_c(target, obs_et, "J2000", "NONE", observer, state.data(), &dummy_lt);
}

double Dist(const std::vector<double>& state1, const std::vector<double>& state2){
	return std::sqrt((state1[0] - state2[0]) * (state1[0] - state2[0]) + (state1[1] - state2[1]) * (state1[1] - state2[1]) + (state1[2] - state2[2]) * (state1[2] - state2[2]));
}

double Norm(const std::vector<double>& v){
	double res = 0.0;
	for(size_t i = 0; i < v.size(); i++){
		res += v[i] * v[i];
	}
	return std::sqrt(res);
}

std::vector<double> ScaleVector(const std::vector<double>& v, const double c, const size_t offset = 0){
	std::vector<double> res(3, 0);
	if (3 + offset > v.size()){
		throw std::invalid_argument("Offset must be less than 4");
	}

	for(size_t i = 0; i < 3; i++){
		res[i] = v[i + offset] * c;
	}

	return res;
}

std::vector<double> AddVectors(const std::vector<double>& v1, const std::vector<double> &v2, const int sign = 0, const size_t offset = 0){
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

double DotProduct(const std::vector<double>& state1, const std::vector<double>& state2, size_t offset1 = 0, size_t offset2 = 0){
	if (offset1 + 3 > state1.size() || offset2 + 3 > state2.size()){
		throw std::invalid_argument("Wrong offsets");
	}
	return state1[offset1 + 0] * state2[offset2 + 0] + state1[offset1 + 1] * state2[offset2 + 1] + state1[offset1 + 2] * state2[offset2 + 2];
}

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


/** @brief Compute MESSENGER state vector derivative. */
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


	for(size_t i = 0; i < 6; i++){
		if (i < 3)	derivative[i] = state[i+3];
		else	derivative[i] = a_mess_rel[i - 3];
	}

}

double RootMeanSquare(const std::vector<double>& a, const std::vector<double>& b) {
	// ASSERT: vectors have same sizes
	double sum = 0.0;
	for (size_t i = 0; i < 3; ++i) { sum += (a[i] - b[i]) * (a[i] - b[i]); }
	return std::sqrt(sum / 3);
}

template<typename T>
std::ostream& operator<<(std::ostream& stream, const std::vector<T>& data) {
	for (const T& v : data) stream << v << ' ';
	return stream;
}

int main() {
	
	furnsh_c(REF_KERNEL);
	furnsh_c(BASE_KERNEL);
	
	std::vector<double> state(STATE_LEN);
	GetBodyState("MESSENGER", state, "Mercury", INITIAL_ET);
	// NOTICE: with furnished BASE_KERNEL can compute state_MES^SSB  

	RK8 solver{state, Derivative};
	
	double et = INITIAL_ET, rms = 0.0;
	std::vector<double> ref_state(STATE_LEN);
	for (size_t i = 0; i < RUN_HOURS * 60 * 60 / ET_STEP; ++i) {
		// WARNING:
		// - will be changed to [from; to] format
		// - will use solvers with adaptive step
		
		solver.Step(et, ET_STEP);
		et += ET_STEP;
	
		GetBodyState("MESSENGER", ref_state, "Mercury", et);
		rms = RootMeanSquare(state, ref_state);

		std::cout << std::setprecision(16) << et << ' ' << state << ref_state << ' ' << rms << '\n'; // FIXME: scientific notation lose precision
	}
	
	// TEST: |RMS| <= 1700m // TODO: later by python
}




