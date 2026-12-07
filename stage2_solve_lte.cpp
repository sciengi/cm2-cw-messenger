/**
 * @file 
 * @brief Stage 2: solution of Light-Time equations
 */

#include <iomanip>
#include <iostream>
#include <vector>

#include <interpolation/cubic_spline.hpp>
#include <messenger/orbit.hpp>
#include <cstddef>
#include <math/vec_ops.hpp>
#include <memory>

#include <array>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sofa.h>
#include <qd/qd_real.h>
#include <cmath>
#include <algorithm>
#include <map>
#include <string_view>

using BodyPosition = CompositeInterpolant;

struct DsnStation {
    std::array<double, 3> position_m;
    std::array<double, 3> velocity_m_per_year;
};

DsnStation ReadDsnStation(const char* path, int station_id) {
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

    // SOFA's C interface takes a two-part Julian Date as two doubles.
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

    // GM values from the assignment. For outer planets, use the system
    // barycenter with the corresponding system GM.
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

    // Moyer (8-55), (8-62)–(8-65), with gamma = 1.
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

template <typename Time>
Time SolveLightTimeEquation(
    Time observation_time,
    const BodyPosition& observer_body_pos,
    const BodyPosition& emission_body_pos,
    std::size_t iter_count,
    bool include_relativistic_delay = true
) {
    constexpr double speed_of_light_km_s = 299792.458;

    std::vector<double> observer_position(3);
    std::vector<double> emitter_position(3);

    observer_body_pos(static_cast<double>(observation_time), observer_position);

    Time emission_time = observation_time;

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

        emission_time = observation_time
            - (distance_km / speed_of_light_km_s + relativistic_delay);
    }

    return emission_time;
}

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

    for (const auto& state : orbit) {
        const double et = orbit.GetCurrentTime();

        messenger_model::GetBodyState(
            "MERCURY", mercury_state, "SOLAR SYSTEM BARYCENTER", et
        );

        times.push_back(et);
        x.push_back(mercury_state[0] + state[0]);
        y.push_back(mercury_state[1] + state[1]);
        z.push_back(mercury_state[2] + state[2]);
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

CompositeInterpolant ReadEopInterpolants(const char* path) {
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

void RunDemo() {

	const double MES_INITIAL_ET = 354398178.186; // 2455646.83 JD
	const double MES_ET_STEP    = 60.0;          // sec
	const double MES_RUN_HOURS  = 20.0;		
	auto messenger_pos = ComputeMessengerOrbit(MES_INITIAL_ET, MES_ET_STEP, MES_RUN_HOURS);
	
	const char* DSN_INFO_FILE = "eph/stations_19jul2013.txt";
	const char* EOP2_FILE     = "eph/eop2.txt";

	
	const auto station = ReadDsnStation(DSN_INFO_FILE, 34);
	const auto eop_by_mjd_tai = ReadEopInterpolants(EOP2_FILE);
	const auto dsn_pos = ComputeDsnPosition(
		station, eop_by_mjd_tai, MES_INITIAL_ET, MES_ET_STEP, MES_RUN_HOURS
	);

	constexpr std::size_t iter_count = 7;
	const double t3 = MES_INITIAL_ET + 30.0 * 60.0;
	const double t2 = SolveLightTimeEquation(t3, dsn_pos, messenger_pos, iter_count);
	const double t1 = SolveLightTimeEquation(t2, messenger_pos, dsn_pos, iter_count);

	const double t2_geometric = SolveLightTimeEquation(
		t3, dsn_pos, messenger_pos, iter_count, false
	);
	const double t1_geometric = SolveLightTimeEquation(
		t2_geometric, messenger_pos, dsn_pos, iter_count, false
	);

	if (!(t1 < t2 && t2 < t3 && t1_geometric < t2_geometric && t2_geometric < t3)) {
		throw std::runtime_error("Invalid light-time solution");
	}

	const double downlink_seconds = t3 - t2;
	const double uplink_seconds = t2 - t1;
	constexpr double microseconds_per_second = 1e6;
	std::cout << std::fixed << std::setprecision(9);
	std::cout << "t3 - t2 = " << downlink_seconds << " s\n";
	std::cout << "t2 - t1 = " << uplink_seconds << " s\n";
	std::cout << std::setprecision(3);
	std::cout << "Relativistic change on downlink = "
	          << (t2_geometric - t2) * microseconds_per_second << " us\n";
	std::cout << "Relativistic change on uplink = "
	          << (uplink_seconds - (t2_geometric - t1_geometric))
	              * microseconds_per_second << " us\n";
}

constexpr long double JulianTdbToEt(long double jd) {
    return (jd - 2451545.0L) * 86400.0L;
}

struct LightTimeReference {
    std::size_t line_number;
    int station_id;
    long double t3_et;
    long double downlink;
    long double uplink;
    long double t1_et;
};

std::vector<LightTimeReference> ReadLightTimeReference(const char* path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error(std::string("Cannot open reference file: ") + path);
    }

    std::string line;
    if (!std::getline(input, line) || !line.starts_with("JD_TDB_t3")) {
        throw std::runtime_error("Unexpected header in Light-Time reference file");
    }

    std::vector<LightTimeReference> rows;
    for (std::size_t line_number = 2; std::getline(input, line); ++line_number) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) {
            continue;
        }

        std::istringstream fields(line);
        LightTimeReference row{};
        long double t3_jd, t1_jd;
        if (!(fields >> t3_jd >> row.downlink >> row.uplink >> t1_jd >> row.station_id)) {
            throw std::runtime_error("Invalid Light-Time reference line "
                                     + std::to_string(line_number));
        }

        row.line_number = line_number;
        row.t3_et = JulianTdbToEt(t3_jd);
        row.t1_et = JulianTdbToEt(t1_jd);
        if (!(std::isfinite(row.t3_et) && std::isfinite(row.t1_et)
              && row.t1_et < row.t3_et
              && std::isfinite(row.downlink) && row.downlink > 0.0L
              && std::isfinite(row.uplink) && row.uplink > 0.0L)) {
            throw std::runtime_error("Invalid epoch or delay on reference line "
                                     + std::to_string(line_number));
        }
        rows.push_back(row);
    }

    if (rows.empty() || input.bad()) {
        throw std::runtime_error("No complete Light-Time reference data");
    }
    return rows;
}

struct LightTimeComparison {
    const LightTimeReference* reference = nullptr;
    long double downlink = 0.0L;
    long double uplink = 0.0L;
    long double t1_et = 0.0L;
};

struct MaximumDifference {
    long double absolute_error = -1.0L;
    std::size_t line_number = 0;
    int station_id = 0;
    long double reference_value = 0.0L;
    long double computed_value = 0.0L;

    void Update(const LightTimeReference& row, long double ref, long double calc) {
        const long double error = std::abs(ref - calc);
        if (error > absolute_error) {
            absolute_error = error;
            line_number = row.line_number;
            station_id = row.station_id;
            reference_value = ref;
            computed_value = calc;
        }
    }

    void Print(const char* name) const {
        std::cout << "Максимальное расхождение " << name << ": "
                  << std::scientific << std::setprecision(15) << absolute_error
                  << " s (строка " << line_number << ", DSN " << station_id
                  << std::fixed << std::setprecision(12)
                  << ", ref = " << reference_value << ", calc = " << computed_value << ")\n";
    }
};

void WriteComparisonCsv(
    const char* path,
    const std::vector<LightTimeComparison>& results
) {
    std::ofstream csv(path);
    if (!csv) {
        throw std::runtime_error(std::string("Cannot open comparison CSV: ") + path);
    }
    csv << "line,dsn,t3_et_s,down_obs_minus_model_s,"
           "up_obs_minus_model_s,t1_obs_minus_model_s\n";
    csv << std::setprecision(18);
    for (const auto& result : results) {
        const auto& row = *result.reference;
        csv << row.line_number << ',' << row.station_id << ','
            << row.t3_et << ',' << row.downlink - result.downlink << ','
            << row.uplink - result.uplink << ',' << row.t1_et - result.t1_et << '\n';
    }
    csv.close();
    if (!csv) {
        throw std::runtime_error(std::string("Cannot write comparison CSV: ") + path);
    }
}

void CompareWithReference(const char* reference_path, const char* csv_path) {
    const auto rows = ReadLightTimeReference(reference_path);
    const auto eop = ReadEopInterpolants("eph/eop2.txt");
    long double first_t1 = rows.front().t1_et;
    long double last_t3 = rows.front().t3_et;
    for (const auto& row : rows) {
        first_t1 = std::min(first_t1, row.t1_et);
        last_t3 = std::max(last_t3, row.t3_et);
    }

    constexpr double step_seconds = 60.0;
    const double initial_et = static_cast<double>(first_t1) - 2.0 * step_seconds;
    const double duration_hours =
        (static_cast<double>(last_t3) - initial_et + 3.0 * step_seconds) / 3600.0;
    const auto spacecraft = ComputeMessengerOrbit(initial_et, step_seconds, duration_hours);

    std::map<int, BodyPosition> stations;
    MaximumDifference downlink, uplink, transmission;
    std::vector<LightTimeComparison> results;
    results.reserve(rows.size());
    for (const auto& row : rows) {
        auto station = stations.find(row.station_id);
        if (station == stations.end()) {
            const auto catalog = ReadDsnStation("eph/stations_19jul2013.txt", row.station_id);
            station = stations.emplace(
                row.station_id, ComputeDsnPosition(catalog, eop, initial_et, step_seconds, duration_hours)
            ).first;
        }

        const auto& dsn = station->second;
        constexpr std::size_t iter_count = 7;
        const long double t2 = SolveLightTimeEquation(row.t3_et, dsn, spacecraft, iter_count);
        const long double t1 = SolveLightTimeEquation(t2, spacecraft, dsn, iter_count);
        if (!(t1 < t2 && t2 < row.t3_et)) {
            throw std::runtime_error("Invalid light-time solution on reference line "
                                     + std::to_string(row.line_number));
        }

        const LightTimeComparison result{&row, row.t3_et - t2, t2 - t1, t1};
        downlink.Update(row, row.downlink, result.downlink);
        uplink.Update(row, row.uplink, result.uplink);
        transmission.Update(row, row.t1_et, result.t1_et);
        results.push_back(result);
    }

    WriteComparisonCsv(csv_path, results);
    std::cout << "Орбита: RK8. Записей: " << rows.size()
              << ", станций DSN: " << stations.size() << '\n';
    downlink.Print("DOWNLINK");
    uplink.Print("UPLINK");
    transmission.Print("t1");
    std::cout << "График OBS - model: данные записаны в " << csv_path << '\n';
}

int main(int argc, char** argv) {
    try {
        if (argc == 1) {
            RunDemo();
            return 0;
        }
        const std::string_view mode = argv[1];
        if (mode != "--compare" || argc > 4) {
            std::cerr << "Usage: " << argv[0]
                      << " [--compare [lt_4.txt [output.csv]]]\n";
            return 2;
        }
        const char* reference_path = argc >= 3 ? argv[2] : "eph/lt_4.txt";
        const char* csv_path = argc >= 4 ? argv[3] : "stage2_obs_minus_model.csv";
        CompareWithReference(reference_path, csv_path);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
