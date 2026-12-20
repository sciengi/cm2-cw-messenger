#ifndef RESOURCES_DOPPLER_HPP
#define RESOURCES_DOPPLER_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace doppler {

constexpr long double J2000 = 2451545.0L;
constexpr long double SECONDS_PER_DAY = 86400.0L;
constexpr long double M2 = 880.0L / 749.0L;

inline long double JulianTaiToSeconds(long double jd1, long double jd2) {
    return ((jd1 - J2000) + jd2) * SECONDS_PER_DAY;
}

struct ObservationReferenceRecord {
    long double t3_tai;
    long double obs_F2;
    long double freq_ref;
    long double compression_time;
    int recv_id;
    int transm_id;
    std::size_t line_number;
};

class ObservationFile {
private:
    std::vector<ObservationReferenceRecord> data;
    std::unordered_map<long double, std::vector<std::size_t>> index;

public:
    explicit ObservationFile(const char* path = "eph/obs_4.txt") {
        std::ifstream file(path);
        if (!file)
            throw std::runtime_error(std::string("Cannot open observation file: ") + path);

        long long count;
        if (!(file >> count) || count < 0)
            throw std::runtime_error("Invalid observation file header");

        std::string line;
        std::getline(file, line);

        for (long long i = 0; i < count; ++i) {
            if (!std::getline(file, line))
                throw std::runtime_error("Unexpected end of observation file");

            std::istringstream row(line);
            long double jd1, jd2, compression, high, low, obs_int, obs_frac;
            int type, recv_id, transm_id;

            if (!(row >> jd1 >> jd2 >> type >> compression >> high >> low
                      >> recv_id >> transm_id >> obs_int >> obs_frac))
                throw std::runtime_error("Invalid observation line " + std::to_string(i + 2));

            if (type != 12)
                continue;

            ObservationReferenceRecord record{
                JulianTaiToSeconds(jd1, jd2),
                obs_int + obs_frac * 1.0e-9L,
                (high * 16777216.0L + low) / 1000.0L,
                compression / 100.0L,
                recv_id, transm_id, static_cast<std::size_t>(i + 2)
            };

            if (!std::isfinite(record.t3_tai) || !std::isfinite(record.obs_F2)
                    || !std::isfinite(record.freq_ref) || record.freq_ref < 0
                    || !std::isfinite(record.compression_time) || record.compression_time <= 0
                    || recv_id <= 0 || transm_id <= 0)
                throw std::runtime_error("Invalid observation values at line " + std::to_string(i + 2));

            index[record.t3_tai].push_back(data.size());
            data.push_back(record);
        }
    }

    const std::vector<ObservationReferenceRecord>& Records() const { return data; }

    const std::vector<std::size_t>& Find(long double t3_tai) const {
        return index.at(t3_tai);
    }

    bool HasUniqueTimes() const { return index.size() == data.size(); }
};

struct RampFileRecord {
    long double start_time;
    long double end_time;
    long double start_freq;
    long double rate;
    int station_id;
};

class RampFileParser {
private:
    std::unordered_map<int, std::vector<RampFileRecord>> data;

public:
    explicit RampFileParser(const char* path = "eph/ramps_4.txt") {
        std::ifstream file(path);
        if (!file)
            throw std::runtime_error(std::string("Cannot open ramp file: ") + path);

        std::string marker;
        while (file >> marker) {
            int station_id;
            long long count;
            if (marker != "d" || !(file >> station_id >> count) || station_id <= 0 || count < 0)
                throw std::runtime_error("Invalid ramp block header");

            auto& ramps = data[station_id];
            for (long long i = 0; i < count; ++i) {
                long double jd1, jd2, end_jd1, end_jd2, rate_int, rate_frac, freq3;
                long long freq1, freq2;
                int id1, id2;

                if (!(file >> jd1 >> jd2 >> id1 >> rate_int >> rate_frac
                           >> freq1 >> freq2 >> freq3 >> id2 >> end_jd1 >> end_jd2))
                    throw std::runtime_error("Invalid ramp record for station " + std::to_string(station_id));

                RampFileRecord ramp{
                    JulianTaiToSeconds(jd1, jd2),
                    JulianTaiToSeconds(end_jd1, end_jd2),
                    freq1 * 1000000000.0L + freq2 % 1000000000LL + freq3 * 1.0e-9L,
                    rate_int + rate_frac * 1.0e-9L,
                    station_id
                };

                if (id1 != station_id || id2 != station_id
                        || !std::isfinite(ramp.start_time) || !std::isfinite(ramp.end_time)
                        || ramp.start_time >= ramp.end_time
                        || !std::isfinite(ramp.start_freq) || ramp.start_freq <= 0
                        || !std::isfinite(ramp.rate))
                    throw std::runtime_error("Invalid ramp values for station " + std::to_string(station_id));

                ramps.push_back(ramp);
            }
        }

        for (auto& [id, ramps] : data) {
            std::sort(ramps.begin(), ramps.end(), [](const auto& a, const auto& b) {
                return a.start_time < b.start_time;
            });
            for (std::size_t i = 1; i < ramps.size(); ++i) {
                if (ramps[i].start_time < ramps[i - 1].end_time)
                    throw std::runtime_error("Overlapping ramps for station " + std::to_string(id));
            }
        }
    }

    std::size_t Size() const {
        std::size_t size = 0;
        for (const auto& [id, ramps] : data)
            size += ramps.size();
        return size;
    }

    void GetCoveredRamps(int station_id, long double start_time, long double end_time,
                         std::vector<RampFileRecord>& result) const {
        result.clear();
        if (!(start_time < end_time))
            throw std::invalid_argument("Invalid transmission interval");

        const auto station = data.find(station_id);
        if (station == data.end())
            return;

        const auto& ramps = station->second;
        auto it = std::upper_bound(ramps.begin(), ramps.end(), start_time,
            [](long double t, const RampFileRecord& ramp) { return t < ramp.end_time; });

        for (; it != ramps.end() && it->start_time < end_time; ++it)
            result.push_back(*it);
    }

    long double IntegrateWithWidth(int station_id, long double start_time,
                                   long double width,
                                   long double* ft_s = nullptr,
                                   long double* ft_e = nullptr) const {
        if (!std::isfinite(start_time) || !std::isfinite(width) || width <= 0)
            throw std::invalid_argument("Invalid precision width");

        const auto station = data.find(station_id);
        if (station == data.end())
            throw std::runtime_error("Missing ramps for station " + std::to_string(station_id));

        const auto& ramps = station->second;
        auto it = std::upper_bound(ramps.begin(), ramps.end(), start_time,
            [](long double t, const RampFileRecord& ramp) { return t < ramp.end_time; });

        long double start_frequency = 0.0L;
        long double elapsed = 0.0L;
        long double integral = 0.0L;

        for (; it != ramps.end() && elapsed < width; ++it) {
            const long double ramp_start = it->start_time - start_time;
            const long double ramp_end = it->end_time - start_time;
            if (ramp_start > elapsed)
                throw std::runtime_error("Gap in ramp coverage for station " + std::to_string(station_id));

            const long double remaining = width - elapsed;
            const long double available = ramp_end - elapsed;
            if (available <= 0)
                continue;

            const long double dt = std::min(remaining, available);
            const long double freq = it->start_freq + it->rate * (elapsed - ramp_start);
            if (elapsed == 0.0L)
                start_frequency = freq;
            integral += dt * (freq + it->rate * dt / 2);

            if (remaining <= available) {
                if (ft_s) *ft_s = start_frequency;
                if (ft_e) *ft_e = freq + it->rate * dt;
                return integral;
            }

            elapsed = ramp_end;
        }

        throw std::runtime_error("Incomplete ramp coverage for station " + std::to_string(station_id));
    }

    long double Integrate(int station_id, long double start_time, long double end_time) const {
        std::vector<RampFileRecord> ramps;
        GetCoveredRamps(station_id, start_time, end_time, ramps);

        long double integral = 0.0L;
        long double current = start_time;

        for (const auto& ramp : ramps) {
            if (ramp.start_time > current)
                throw std::runtime_error("Gap in ramp coverage for station " + std::to_string(station_id));

            const long double a = current;
            const long double b = std::min(ramp.end_time, end_time);
            if (b <= a)
                continue;

            const long double dt = b - a;
            const long double freq_a = ramp.start_freq + ramp.rate * (a - ramp.start_time);
            integral += dt * (freq_a + ramp.rate * dt / 2);
            current = b;
        }

        if (current < end_time)
            throw std::runtime_error("Incomplete ramp coverage for station " + std::to_string(station_id));

        return integral;
    }
};

inline long double ComputeF2(long double freq_ref, long double compression_time,
                             long double integral) {
    if (!(compression_time > 0))
        throw std::invalid_argument("Compression time must be positive");
    return M2 * (freq_ref - integral / compression_time);
}

} // namespace doppler

#endif
