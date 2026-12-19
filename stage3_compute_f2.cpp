
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

#include <messenger/orbit.hpp>
#include <resources/dsn.hpp>
#include <messenger/doppler.hpp>
using namespace messenger;
using namespace doppler;



void RunStage3(const ObservationFile& observations, const RampFileParser& ramps,
               double initial_et, double duration_hours) {
    constexpr double step = 60.0;
    constexpr double margin = 1800.0;

    // The existing interpolator stores samples up to (but not including) the final epoch.
    const long double last_et = initial_et + std::floor(duration_hours * 3600 / step) * step - 2 * step;
    const long double safe_first_tai = TdbToTai(initial_et + margin);
    const long double safe_last_tai = TdbToTai(last_et);

    std::vector<const ObservationReferenceRecord*> selected;
    std::set<int> station_ids;
    std::size_t outside_interval = 0;

    for (const auto& record : observations.Records()) {
        const long double half_count = record.compression_time / 2;
        if (record.t3_tai - half_count < safe_first_tai ||
            record.t3_tai + half_count > safe_last_tai) {
            ++outside_interval;
            continue;
        }

        selected.push_back(&record);
        station_ids.insert(record.recv_id);
        station_ids.insert(record.transm_id);
    }

    std::cout << "Outside safe orbit interval: " << outside_interval << '\n';
    if (selected.empty())
        throw std::runtime_error("No observations inside the selected orbit interval");

    const auto spacecraft = ComputeMessengerOrbit(initial_et, step, duration_hours);
    const std::vector<int> ids(station_ids.begin(), station_ids.end());
    const auto stations = ComputeDsnPositions(ids, initial_et, step, duration_hours);

    std::filesystem::create_directories("check");
    std::ofstream csv("check/stage3_obs_minus_model.csv");
    if (!csv)
        throw std::runtime_error("Cannot open output CSV");

    csv << "t3_et_s,recv_id,transm_id,obs_F2_Hz,model_F2_Hz,obs_minus_model_Hz\n"
        << std::setprecision(std::numeric_limits<long double>::max_digits10);

    std::size_t calculated = 0;
    std::size_t rejected = 0;

    for (const auto* record : selected) {
        try {
            const long double model = ComputeModelF2(*record, ramps, spacecraft, stations);
            const long double error = record->obs_F2 - model;
            if (!std::isfinite(error))
                throw std::runtime_error("Non-finite Doppler residual");

            csv << TaiToTdb(record->t3_tai) << ',' << record->recv_id << ','
                << record->transm_id << ',' << record->obs_F2 << ',' << model << ','
                << error << '\n';

            ++calculated;
        } catch (const std::runtime_error& e) {
            if (rejected < 10)
                std::cerr << "Observation line " << record->line_number << ": " << e.what() << '\n';
            ++rejected;
        }
    }

    csv.close();
    if (!csv)
        throw std::runtime_error("Cannot write output CSV");

    std::cout << "Calculated: " << calculated << '\n'
              << "Rejected: " << rejected << '\n';
    if (calculated == 0)
        throw std::runtime_error("No Doppler values calculated");

    std::cout << "Output: check/stage3_obs_minus_model.csv\n";
}

int main() {
    try {
        const ObservationFile observations;
        const RampFileParser ramps;
        const auto& records = observations.Records();

        if (records.empty())
            throw std::runtime_error("No type 12 observations");

        std::cout << "Observations: " << records.size() << '\n'
                  << "Ramp records: " << ramps.Size() << '\n';

        long double first_tai = std::numeric_limits<long double>::infinity();
        long double last_tai = -std::numeric_limits<long double>::infinity();

        for (const auto& record : records) {
            first_tai = std::min(first_tai, record.t3_tai - record.compression_time / 2);
            last_tai = std::max(last_tai, record.t3_tai + record.compression_time / 2);
        }

        const double initial_et = static_cast<double>(std::floor(TaiToTdb(first_tai) - 1860.0L));
        const long double end_et = TaiToTdb(last_tai) + 240.0L;
        const double duration_hours = static_cast<double>(std::ceil((end_et - initial_et) / 60) / 60);

        RunStage3(observations, ramps, initial_et, duration_hours);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Stage 3: " << e.what() << '\n';
        return 1;
    }
}
