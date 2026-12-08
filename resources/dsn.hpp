#ifndef RESOURSES_DSN_HPP
#define RESOURCES_DSN_HPP


/**
 * @file
 * @brief Routines to obtain data about Deep Space Network stations with EOP corrections
 */

#include <array>
 
#include <interpolation/cubic_spline.hpp>
 
struct DsnStation {
    std::array<double, 3> position_m;
    std::array<double, 3> velocity_m_per_year;
};

DsnStation ReadDsnStation(int station_id, const char* path = "eph/stations_19jul2013.txt");

CompositeInterpolant ReadEopInterpolants(const char* path = "eph/eop2.txt");

BodyPosition ComputeDsnPosition(
    const DsnStation& station,
    const CompositeInterpolant& eop_by_mjd_tai,
    double initial_et,
    double step_seconds,
    double duration_hours
);

#endif