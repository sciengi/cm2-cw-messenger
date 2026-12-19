#include <messenger/orbit.hpp>
#include <iostream>


BodyPosition ComputeMessengerOrbit(
    double initial_et,
    double step_seconds,
    double duration_hours
) {
    std::vector<double> messenger_state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState(
        "MESSENGER", messenger_state, "MERCURY", initial_et
    );

    OrbitStateSequence<RK8> orbit(
        messenger_state, initial_et, step_seconds, duration_hours
    );

    std::vector<double> mercury_state(messenger_model::STATE_LEN);
    std::vector<double> times, x, y, z;

    std::size_t step = 0;
    const std::size_t total_steps = duration_hours * 3600 / step_seconds;
    std::cerr << "Orbit integration: 0/" << total_steps << std::flush;

    for (const auto& state : orbit) {
        const double et = orbit.GetCurrentTime();

        messenger_model::GetBodyState(
            "MERCURY", mercury_state, "SOLAR SYSTEM BARYCENTER", et
        );

        times.push_back(et);
        x.push_back(mercury_state[0] + state[0]);
        y.push_back(mercury_state[1] + state[1]);
        z.push_back(mercury_state[2] + state[2]);

        ++step;
        if (step % 50 == 0 || step == total_steps) {
            std::cerr << "\rOrbit integration: " << step << "/"
                      << total_steps << std::flush;
        }
    }
    std::cerr << '\n';

    BodyPosition position;
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, x)
    );
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, y)
    );
    position.components.push_back(
        std::make_unique<CubicSplineInterpolant>(times, z)
    );
    return position;
}
