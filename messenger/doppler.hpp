#ifndef MESSENGER_DOPPLER_HPP
#define MESSENGER_DOPPLER_HPP

#include <unordered_map>

#include <interpolation/cubic_spline.hpp>
#include <resources/doppler.hpp>

namespace messenger {

/** @brief Compute model F2 at point of observation reference. */	
long double ComputeModelF2(const doppler::ObservationReferenceRecord& record,
                           const doppler::RampFileParser& ramps,
                           const BodyPosition& spacecraft,
                           const std::unordered_map<int, BodyPosition>& stations);
						   
/** @brief Pack of utility functions to work with observations time. */
long double TaiMinusTdb(long double tdb);
long double TdbToTai(long double tdb);
long double TaiToTdb(long double tai);

}

#endif