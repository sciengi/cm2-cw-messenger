#include <lighttime/equation.hpp>

#include <cmath>

#include <messenger/model.hpp>
#include <math/vec_ops.hpp>


double ComputeRelativisticLightTimeDelay(
    const std::vector<double>& observer_position,
    const std::vector<double>& emitter_position,
    double observation_time,
    double emission_time,
    double speed_of_light_km_s
) {
    struct GravitatingBody {
        const char* spice_name;
        double gm_km3_s2;
        bool is_sun;
    };

	// FIXME: copy from messenger model
    constexpr GravitatingBody bodies[] = {
        {"SUN",               132712440041.279419, true},
        {"MERCURY",                  22031.868551, false},
        {"VENUS",                   324858.592000, false},
        {"EARTH",                   398600.435507, false},
        {"MARS BARYCENTER",          42828.375816, false},
        {"JUPITER BARYCENTER",   126712764.100000, false},
        {"SATURN BARYCENTER",     37940584.841800, false},
        {"URANUS BARYCENTER",      5794556.400000, false},
        {"NEPTUNE BARYCENTER",     6836527.100580, false},
        {"PLUTO BARYCENTER",           975.500000, false},
        {"MOON",                      4902.800118, false},
    };

    std::vector<double> body_at_reception(messenger_model::STATE_LEN);
    std::vector<double> body_at_emission(messenger_model::STATE_LEN);
    double delay_seconds = 0.0;

    for (const auto& body : bodies) {
        messenger_model::GetBodyState(
            body.spice_name, body_at_reception, "SOLAR SYSTEM BARYCENTER",
            observation_time
        );
        messenger_model::GetBodyState(
            body.spice_name, body_at_emission, "SOLAR SYSTEM BARYCENTER",
            emission_time
        );

        const double r_reception = vec_ops::Dist(observer_position, body_at_reception);
        const double r_emission = vec_ops::Dist(emitter_position, body_at_emission);

        std::array<double, 3> difference{};
        for (std::size_t i = 0; i < difference.size(); ++i) {
            const double receiver_from_body = observer_position[i] - body_at_reception[i];
            const double emitter_from_body = emitter_position[i] - body_at_emission[i];
            difference[i] = receiver_from_body - emitter_from_body;
        }
        const double r_between = std::hypot(difference[0], difference[1], difference[2]);
        const double gravitational_length_km =
            2.0 * body.gm_km3_s2 / (speed_of_light_km_s * speed_of_light_km_s);
        const double bending_term_km = body.is_sun ? gravitational_length_km : 0.0;
        const double denominator = r_reception + r_emission - r_between + bending_term_km;
        if (!(denominator > 0.0)) {
            throw std::runtime_error(
                std::string("Invalid light-time geometry for ") + body.spice_name
            );
        }

        delay_seconds += (gravitational_length_km / speed_of_light_km_s)
            * std::log1p(2.0 * r_between / denominator);
    }

    return delay_seconds;
}

// FIXME: why it was a template???

long double SolveLightTimeEquation(
    long double observation_time,
    const BodyPosition& observer_body_pos,
    const BodyPosition& emission_body_pos,
    std::size_t iter_count,
    bool include_relativistic_delay,
    long double* delay_seconds
) {
    constexpr double speed_of_light_km_s = 299792.458;

    std::vector<double> observer_position(3);
    std::vector<double> emitter_position(3);

    observer_body_pos(static_cast<double>(observation_time), observer_position);

    long double emission_time = observation_time;
    long double delay = 0.0L;

    for (std::size_t i = 0; i < iter_count; ++i) {
        emission_body_pos(static_cast<double>(emission_time), emitter_position);

        const double distance_km =
            vec_ops::Dist(observer_position, emitter_position);

        const double relativistic_delay = include_relativistic_delay
            ? ComputeRelativisticLightTimeDelay(
                  observer_position, emitter_position,
                  static_cast<double>(observation_time),
                  static_cast<double>(emission_time), speed_of_light_km_s
              )
            : 0.0;

        delay = static_cast<long double>(distance_km) / speed_of_light_km_s
            + static_cast<long double>(relativistic_delay);
        emission_time = observation_time - delay;
    }

    if (delay_seconds)
        *delay_seconds = delay;

    return emission_time;
}


