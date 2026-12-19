#include <messenger/doppler.hpp>
#include <messenger/orbit.hpp>
#include <lighttime/equation.hpp>
#include <cmath>
#include <stdexcept>


static messenger::LightTimeResult ComputeRoundTripDelayTai(long double t3,
                                    const BodyPosition& spacecraft,
                                    const BodyPosition& receiver,
                                    const BodyPosition& transmitter) {
    long double downlink, uplink;
    const long double t2 = SolveLightTimeEquation(t3, receiver, spacecraft, 7, true, &downlink);
    if (!std::isfinite(t2) || !(t2 < t3))
        throw std::runtime_error("Invalid downlink time");

    const long double t1 = SolveLightTimeEquation(t2, spacecraft, transmitter, 7, true, &uplink);
    if (!std::isfinite(t1) || !(t1 < t2))
        throw std::runtime_error("Invalid uplink time");

    return {t1, t2, t3, downlink + uplink + (messenger::TaiMinusTdb(t3) - messenger::TaiMinusTdb(t1))};
}

namespace messenger {
	
using namespace doppler;
using namespace messenger_model;
	
long double ComputeModelF2(const ObservationReferenceRecord& record,
                           const RampFileParser& ramps,
                           const BodyPosition& spacecraft,
                           const std::unordered_map<int, BodyPosition>& stations,
                           DopplerDetails* details) {
    const long double half_count = record.compression_time / 2;
    const long double t3s = TaiToTdb(record.t3_tai - half_count);
    const long double t3e = TaiToTdb(record.t3_tai + half_count);
    const auto& receiver = stations.at(record.recv_id);
    const auto& transmitter = stations.at(record.transm_id);

    const auto start = ComputeRoundTripDelayTai(t3s, spacecraft, receiver, transmitter);
    const auto end = ComputeRoundTripDelayTai(t3e, spacecraft, receiver, transmitter);
    const long double rho_s = start.rho_tai;
    const long double rho_e = end.rho_tai;

    const long double t1s_tai = record.t3_tai - half_count - rho_s;
    const long double width = record.compression_time - (rho_e - rho_s);
    long double ft_s, ft_e;
    const long double integral = ramps.IntegrateWithWidth(
        record.transm_id, t1s_tai, width, &ft_s, &ft_e);
    if (details)
        *details = {start, end, ft_s, ft_e};
    return ComputeF2(record.freq_ref, record.compression_time, integral);
}

long double TaiMinusTdb(long double tdb) {
    std::vector<double> state(messenger_model::STATE_LEN);
    messenger_model::GetBodyState("1000000001", state, "1000000000",
                                  static_cast<double>(tdb));
    return static_cast<long double>(state[0]) - 32.184L;
}

long double TdbToTai(long double tdb) {
    return tdb + TaiMinusTdb(tdb);
}

long double TaiToTdb(long double tai) {
    long double tdb = tai + 32.184L;
    for (int i = 0; i < 3; ++i)
        tdb += tai - TdbToTai(tdb);
    return tdb;
}


namespace {
using Vector3 = std::array<long double, 3>;
using Row = std::array<long double, 6>;

Vector3 Direction(const std::vector<double>& from, const std::vector<double>& to) {
    Vector3 n{};
    for (std::size_t i = 0; i < 3; ++i)
        n[i] = static_cast<long double>(to[i]) - from[i];
    const long double norm = std::hypot(n[0], n[1], n[2]);
    if (!(norm > 0) || !std::isfinite(norm))
        throw std::runtime_error("Invalid line-of-sight direction");
    for (auto& x : n) x /= norm;
    return n;
}

long double Dot(const Vector3& a, const std::vector<double>& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

std::vector<double> InterpolatedVelocity(const BodyPosition& position, long double t) {
    constexpr double h = 1.0;
    std::vector<double> left(3), right(3);
    position(static_cast<double>(t - h), left);
    position(static_cast<double>(t + h), right);
    for (std::size_t i = 0; i < 3; ++i)
        right[i] = (right[i] - left[i]) / (2*h);
    return right;
}

Row ComputeDelayRow(const LightTimeResult& lt, const ExtendedOrbit& orbit,
                    const BodyPosition& receiver, const BodyPosition& transmitter) {
    constexpr long double c = 299792.458L;
    std::vector<double> r1(3), r2(3), r3(3), v2(3), phi(36);
    transmitter(static_cast<double>(lt.t1), r1);
    orbit.position(static_cast<double>(lt.t2), r2);
    receiver(static_cast<double>(lt.t3), r3);
    orbit.velocity(static_cast<double>(lt.t2), v2);
    orbit.isochronic(static_cast<double>(lt.t2), phi);
    const auto v1 = InterpolatedVelocity(transmitter, lt.t1);

    const auto n23 = Direction(r2, r3);
    const auto n12 = Direction(r1, r2);
    const long double d23 = c - Dot(n23, v2);
    const long double d12 = c - Dot(n12, v1);
    if (!(d23 > 0) || !(d12 > 0))
        throw std::runtime_error("Invalid light-time derivative denominator");

    const long double tai_rate = 1 + (TaiMinusTdb(lt.t1 + 1) - TaiMinusTdb(lt.t1 - 1))/2;
    Row row{};
    for (std::size_t j = 0; j < 6; ++j) {
        long double p23 = 0, p12 = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            p23 += n23[i] * phi[6*i + j];
            p12 += n12[i] * phi[6*i + j];
        }
        const long double dt2 = p23 / d23;
        const long double dt1 = ((c - Dot(n12, v2))*dt2 - p12) / d12;
        row[j] = -tai_rate * dt1;
        if (!std::isfinite(row[j]))
            throw std::runtime_error("Non-finite light-time derivative");
    }
    return row;
}
} // namespace

std::array<long double, 6> ComputeARow(
    const ObservationReferenceRecord& record,
    const ExtendedOrbit& orbit,
    const std::unordered_map<int, BodyPosition>& stations,
    const DopplerDetails& details) {
    const auto& receiver = stations.at(record.recv_id);
    const auto& transmitter = stations.at(record.transm_id);
    const auto ds = ComputeDelayRow(details.start, orbit, receiver, transmitter);
    const auto de = ComputeDelayRow(details.end, orbit, receiver, transmitter);

    Row row{};
    for (std::size_t j = 0; j < 6; ++j) {
        row[j] = -M2 / record.compression_time *
            (details.ft_e * de[j] - details.ft_s * ds[j]);
        if (!std::isfinite(row[j]))
            throw std::runtime_error("Non-finite A matrix element");
    }
    return row;
}

} // namespace messenger
