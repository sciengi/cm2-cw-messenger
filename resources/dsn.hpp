#ifndef RESOURSES_DSN_HPP
#define RESOURCES_DSN_HPP


/**
 * @file
 * @brief Routines to obtain data about Deep Space Network stations with EOP corrections
 */


#include <unordered_map> 

#include <interpolation/cubic_spline.hpp>


std::unordered_map<int, BodyPosition> ComputeDsnPositions(const std::vector<int> ids, double initial_et, double step_seconds, double duration_hours);

#endif