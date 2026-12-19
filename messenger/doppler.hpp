#ifndef MESSENGER_DOPPLER_HPP
#define MESSENGER_DOPPLER_HPP

#include <unordered_map>
#include <array>

#include <interpolation/cubic_spline.hpp>
#include <resources/doppler.hpp>

struct ExtendedOrbit;

namespace messenger {

struct LightTimeResult {
    long double t1, t2, t3; // TDB, seconds
    long double rho_tai;    // Round-trip delay in TAI seconds
};

struct DopplerDetails {
    LightTimeResult start, end;
    long double ft_s, ft_e; // Transmitted frequencies, Hz
};


/** @brief Compute model F2 at point of observation reference. */	
long double ComputeModelF2(const doppler::ObservationReferenceRecord& record,
                           const doppler::RampFileParser& ramps,
                           const BodyPosition& spacecraft,
                           const std::unordered_map<int, BodyPosition>& stations,
                           DopplerDetails* details = nullptr);

// Row of A = d(OBS - model)/d(beta), beta is the initial six-component state.
std::array<long double, 6> ComputeARow(
    const doppler::ObservationReferenceRecord& record,
    const ExtendedOrbit& orbit,
    const std::unordered_map<int, BodyPosition>& stations,
    const DopplerDetails& details);
						   
/** @brief Pack of utility functions to work with observations time. */
long double TaiMinusTdb(long double tdb);
long double TdbToTai(long double tdb);
long double TaiToTdb(long double tai);

}

#endif