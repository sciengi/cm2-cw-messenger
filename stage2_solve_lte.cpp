/**
 * @file 
 * @brief Stage 2: solution of Light-Time equations
 */

#include <iomanip>
#include <iostream>
#include <fstream>
#include <map>
#include <cmath>

#include <messenger/orbit.hpp>
#include <resources/dsn.hpp>
#include <lighttime/equation.hpp>


// TIP: here a light-time solutions references reader and compare helper-function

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

void CompareWithReference(const char* reference_path, const char* result_path) {
    
	// ------------------------------------------------------------
	const auto rows = ReadLightTimeReference(reference_path);

	long double first_t1 = rows.front().t1_et;
	long double last_t3 = rows.front().t3_et;
	for (const auto& row : rows) {
	    first_t1 = std::min(first_t1, row.t1_et);
	    last_t3 = std::max(last_t3, row.t3_et);
	}
	// ------------------------------------------------------------
	// NOTE: 
	// - in stage3 this part will load observed F2 on t3 instead of Light-Time reference values
	
	const double step_seconds = 60.0;
	const double initial_et = static_cast<double>(first_t1) - 2.0 * step_seconds;
	const double duration_hours =
	        (static_cast<double>(last_t3) - initial_et + 3.0 * step_seconds) / 3600.0;  // FIXME: why use long double if static cast used...?
	const auto spacecraft = ComputeMessengerOrbit(initial_et, step_seconds, duration_hours);

	
	// ----------------------------------------------------------------------------------------------------------------------------------
	const auto eop = ReadEopInterpolants("eph/eop2.txt");
	
	std::map<int, BodyPosition> stations;
	for (const auto& row : rows) {
		auto station = stations.find(row.station_id);
        if (station == stations.end()) {
            const auto catalog = ReadDsnStation(row.station_id);
            station = stations.emplace(
                row.station_id, ComputeDsnPosition(catalog, eop, initial_et, step_seconds, duration_hours)
            ).first;
        }
	}
	// ---------------------------------------------------------------------------------------------------------------------------------- 
	// TODO: move to DSN module as routine: parse all available DSN stations, return map: id -> BodyPosition
	
    MaximumDifference downlink, uplink, transmission;
    std::vector<LightTimeComparison> results;
    results.reserve(rows.size());
    for (const auto& row : rows) {
        	
        const auto& dsn = stations[row.station_id];
		
        const size_t iter_count = 7;
        const long double t2 = SolveLightTimeEquation(row.t3_et, dsn, spacecraft, iter_count);
        const long double t1 = SolveLightTimeEquation(t2, spacecraft, dsn, iter_count);
		if (!(t1 < t2 && t2 < row.t3_et)) {
            throw std::runtime_error("Invalid light-time solution on reference line "
                                     + std::to_string(row.line_number));
        }

        const LightTimeComparison result{&row, row.t3_et - t2, t2 - t1, t1};
        downlink    .Update(row, row.downlink, result.downlink);
        uplink      .Update(row, row.uplink, result.uplink);
        transmission.Update(row, row.t1_et, result.t1_et);
        results.push_back(result);
    }

    WriteComparisonCsv(result_path, results);
    std::cout << "Орбита: RK8. Записей: " << rows.size() << ", станций DSN: " << stations.size() << '\n';
    downlink    .Print("DOWNLINK");
    uplink      .Print("UPLINK");
    transmission.Print("t1");
    std::cout << "График OBS - model: данные записаны в " << result_path << '\n';
}

int main() {

    const char* reference_path = "eph/lt_4.txt";
    const char* csv_path       = "check/stage2_obs_minus_model.csv";
	
    CompareWithReference(reference_path, csv_path);
    
    return 0;
}
