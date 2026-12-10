#include <resources/dsn.hpp>

#include <cmath>
#include <cstddef>
#include <array>
#include <vector>
#include <memory>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>

#include <sofa.h>
#include <qd/qd_real.h>

#include <interpolation/cubic_spline.hpp>
#include <messenger/orbit.hpp>
#include <math/vec_ops.hpp>


struct DsnStation {
    std::array<double, 3> position_m;
    std::array<double, 3> velocity_m_per_year;
};

DsnStation ReadDsnStation(int station_id, const char* path = "eph/stations_19jul2013.txt") {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error(std::string("Cannot open station file: ") + path);
    }

    const std::string wanted_id = std::to_string(station_id);
    std::string line;

    while (std::getline(file, line)) {
        std::istringstream row(line);
        std::string id, diameter, antenna_type;
        DsnStation station{};

        if (row >> id >> diameter >> antenna_type
                >> station.position_m[0] >> station.position_m[1] >> station.position_m[2]
                >> station.velocity_m_per_year[0] >> station.velocity_m_per_year[1]
                >> station.velocity_m_per_year[2] && id == wanted_id) {
            return station;
        }
    }

    throw std::runtime_error("DSN station not found: " + wanted_id);
}

CompositeInterpolant ReadEopInterpolants(const char* path = "eph/eop2.txt") {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error(std::string("Cannot open EOP file: ") + path);
    }

    int row_count;
    if (!(file >> row_count) || row_count < 3) {
        throw std::runtime_error("Invalid EOP row count");
    }

    std::vector<double> times;
    std::array<std::vector<double>, 5> columns;

    for (int row = 0; row < row_count; ++row) {
        double mjd;
        std::array<double, 5> values{};

        if (!(file >> mjd >> values[0] >> values[1] >> values[2]
                   >> values[3] >> values[4])) {
            throw std::runtime_error("Invalid EOP row " + std::to_string(row + 1));
        }

        if (!times.empty() && mjd <= times.back()) {
            throw std::runtime_error("EOP dates must be strictly increasing");
        }

        times.push_back(mjd);
        for (std::size_t i = 0; i < columns.size(); ++i) {
            columns[i].push_back(values[i]);
        }
    }

    CompositeInterpolant eop;
    for (const auto& column : columns) {
        eop.components.push_back(
            std::make_unique<CubicSplineInterpolant>(times, column)
        );
    }

    return eop;
}

std::array<double, 3> ComputeDsnPositionAtEpoch(
    const std::array<double, 3>& station_itrf_m,
    const qd_real (&celestial_to_terrestrial)[3][3],
    double et
) {
    constexpr int meters_per_kilometer = 1000;

    std::vector<double> earth_state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState(
        "EARTH", earth_state, "SOLAR SYSTEM BARYCENTER", et
    );

    std::array<double, 3> station_ssb_km{};
    for (std::size_t i = 0; i < station_ssb_km.size(); ++i) {
        qd_real station_celestial_m{};

        for (std::size_t j = 0; j < station_itrf_m.size(); ++j) {
            station_celestial_m +=
                celestial_to_terrestrial[j][i] * station_itrf_m[j];
        }

        station_ssb_km[i] =
            to_double(earth_state[i] + station_celestial_m / meters_per_kilometer);
    }

    return station_ssb_km;
}

void ComputeCelestialToTerrestrial(
    double et,
    const CompositeInterpolant& eop_by_mjd_tai,
    qd_real (&c2t)[3][3]
) {
    constexpr int j2000_jd = 2451545;
    constexpr double mjd_offset = 2400000.5;
    constexpr int seconds_per_day = 86400;
    constexpr int milliarcseconds_per_turn = 360 * 3600 * 1000;
    static const qd_real mas_to_rad = qd_real::_2pi / milliarcseconds_per_turn;

    std::vector<double> time_state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState(
        "1000000001", time_state, "1000000000", et
    );

    const qd_real tt_offset = (qd_real(et) + time_state[0]) / seconds_per_day;
    const double tt1 = j2000_jd;
    const double tt2 = to_double(tt_offset);

    double tai1, tai2;
    iauTttai(tt1, tt2, &tai1, &tai2);

    const qd_real mjd_tai = (qd_real(tai1) - mjd_offset) + tai2;

    std::vector<double> eop;
    eop_by_mjd_tai(to_double(mjd_tai), eop);
    if (eop.size() != 5) {
        throw std::runtime_error("Expected five EOP values");
    }
    for (double value : eop) {
        if (!std::isfinite(value)) {
            throw std::runtime_error("Epoch outside EOP interpolation range");
        }
    }

    const qd_real ut1_minus_tai_seconds = -qd_real(eop[2]) / 1000;
    double ut11, ut12;
    iauTaiut1(tai1, tai2, to_double(ut1_minus_tai_seconds), &ut11, &ut12);

    double x_model, y_model;
    iauXy06(tt1, tt2, &x_model, &y_model);
    const qd_real x = x_model + eop[3] * mas_to_rad;
    const qd_real y = y_model + eop[4] * mas_to_rad;
    const qd_real xp = eop[0] * mas_to_rad;
    const qd_real yp = eop[1] * mas_to_rad;

    double c2t_sofa[3][3];
    iauC2txy(
        tt1, tt2, ut11, ut12, to_double(x), to_double(y),
        to_double(xp), to_double(yp), c2t_sofa
    );
    for (std::size_t row = 0; row < 3; ++row) {
        for (std::size_t col = 0; col < 3; ++col) {
            c2t[row][col] = c2t_sofa[row][col];
        }
    }
}

BodyPosition ComputeDsnPosition(
    const DsnStation& station,
    const CompositeInterpolant& eop_by_mjd_tai,
    double initial_et,
    double step_seconds,
    double duration_hours
) {
    constexpr double seconds_per_day = 86400.0;
    constexpr double days_per_julian_year = 365.25;
    constexpr double station_epoch_et =
        (2453371.5 - 2451545.0) * seconds_per_day;

    const auto sample_count = static_cast<std::size_t>(
        duration_hours * 3600.0 / step_seconds
    );

    std::vector<double> times, x, y, z;
    for (std::size_t sample = 0; sample < sample_count; ++sample) {
        const double et = initial_et + sample * step_seconds;
        const double elapsed_years =
            (et - station_epoch_et) / (seconds_per_day * days_per_julian_year);

        auto station_itrf_m = station.position_m;
        for (std::size_t i = 0; i < station_itrf_m.size(); ++i) {
            station_itrf_m[i] += station.velocity_m_per_year[i] * elapsed_years;
        }

        qd_real c2t[3][3]{};
        ComputeCelestialToTerrestrial(et, eop_by_mjd_tai, c2t);
        const auto station_ssb_km =
            ComputeDsnPositionAtEpoch(station_itrf_m, c2t, et);

        times.push_back(et);
        x.push_back(station_ssb_km[0]);
        y.push_back(station_ssb_km[1]);
        z.push_back(station_ssb_km[2]);
    }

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

std::unordered_map<int, BodyPosition> ComputeDsnPositions(const std::vector<int> ids, double initial_et, double step_seconds, double duration_hours) {
	const auto eop = ReadEopInterpolants();
	std::unordered_map<int, BodyPosition> stations;
	for (const auto& id : ids) {
		const auto catalog = ReadDsnStation(id);
        stations.emplace(id, ComputeDsnPosition(catalog, eop, initial_et, step_seconds, duration_hours));
	}
	
	return stations;
}
