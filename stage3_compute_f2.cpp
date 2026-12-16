#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <messenger/orbit.hpp>
#include <resources/dsn.hpp>
#include <resources/doppler.hpp>
#include <lighttime/equation.hpp>

using namespace doppler;

long double TdbToTai(long double tdb) {
    std::vector<double> state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState("1000000001", state, "1000000000",
                                  static_cast<double>(tdb));
    return tdb + static_cast<long double>(state[0]) - 32.184L;
}

long double TaiToTdb(long double tai) {
    long double tdb = tai + 32.184L;
    for (int i = 0; i < 3; ++i)
        tdb += tai - TdbToTai(tdb);
    return tdb;
}

long double ComputeTransmissionTime(long double t3,
                                    const BodyPosition& spacecraft,
                                    const BodyPosition& receiver,
                                    const BodyPosition& transmitter) {
    const long double t2 = SolveLightTimeEquation(t3, receiver, spacecraft, 7);
    if (!std::isfinite(t2) || !(t2 < t3))
        throw std::runtime_error("Invalid downlink time");

    const long double t1 = SolveLightTimeEquation(t2, spacecraft, transmitter, 7);
    if (!std::isfinite(t1) || !(t1 < t2))
        throw std::runtime_error("Invalid uplink time");

    return t1;
}

long double ComputeModelF2(const ObservationReferenceRecord& record,
                           const RampFileParser& ramps,
                           const BodyPosition& spacecraft,
                           const std::unordered_map<int, BodyPosition>& stations) {
    const long double half_count = record.compression_time / 2;
    const long double t3s = TaiToTdb(record.t3_tai - half_count);
    const long double t3e = TaiToTdb(record.t3_tai + half_count);
    const auto& receiver = stations.at(record.recv_id);
    const auto& transmitter = stations.at(record.transm_id);

    const long double t1s = ComputeTransmissionTime(t3s, spacecraft, receiver, transmitter);
    const long double t1e = ComputeTransmissionTime(t3e, spacecraft, receiver, transmitter);

    const long double t1s_tai = TdbToTai(t1s);
    const long double t1e_tai = TdbToTai(t1e);
    const long double integral = ramps.Integrate(record.transm_id, t1s_tai, t1e_tai);
    return ComputeF2(record.freq_ref, record.compression_time, integral);
}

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

    long double sum_squared = 0;
    long double maximum = 0;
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

            sum_squared += error * error;
            maximum = std::max(maximum, std::abs(error));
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

    std::cout << std::setprecision(12)
              << "RMS residual: " << std::sqrt(sum_squared / calculated) << " Hz\n"
              << "Maximum absolute residual: " << maximum << " Hz\n"
              << "Output: check/stage3_obs_minus_model.csv\n";
}

int main() {
    try {
        const ObservationFile observations;
        const RampFileParser ramps;
        const auto& records = observations.Records();

        if (records.empty())
            throw std::runtime_error("No type 12 observations");

        std::cout << "Observations: " << records.size() << '\n'
                  << "Unique timestamps: " << std::boolalpha << observations.HasUniqueTimes() << '\n'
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
