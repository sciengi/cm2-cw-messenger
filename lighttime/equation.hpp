#ifndef LIGHTTIME_EQUATION_HPP
#define LIGHTTIME_EQUATION_HPP

/** @file 
  * @brief Routine to solve Light-Time equation with relativistic.
  */

#include <interpolation/cubic_spline.hpp>


template <typename Time>
Time SolveLightTimeEquation(
    Time observation_time,
    const BodyPosition& observer_body_pos,
    const BodyPosition& emission_body_pos,
    size_t iter_count,
    bool include_relativistic_delay = true
);

#endif