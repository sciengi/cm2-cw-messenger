#include <messenger/doppler.hpp>
#include <messenger/orbit.hpp>
#include <lighttime/equation.hpp>


long double ComputeRoundTripDelayTai(long double t3,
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

    return downlink + uplink + (messenger::TaiMinusTdb(t3) - messenger::TaiMinusTdb(t1));
}

namespace messenger {
	
using namespace doppler;
using namespace messenger_model;
	
long double ComputeModelF2(const ObservationReferenceRecord& record,
                           const RampFileParser& ramps,
                           const BodyPosition& spacecraft,
                           const std::unordered_map<int, BodyPosition>& stations) {
    const long double half_count = record.compression_time / 2;
    const long double t3s = TaiToTdb(record.t3_tai - half_count);
    const long double t3e = TaiToTdb(record.t3_tai + half_count);
    const auto& receiver = stations.at(record.recv_id);
    const auto& transmitter = stations.at(record.transm_id);

    const long double rho_s = ComputeRoundTripDelayTai(t3s, spacecraft, receiver, transmitter);
    const long double rho_e = ComputeRoundTripDelayTai(t3e, spacecraft, receiver, transmitter);

    const long double t1s_tai = record.t3_tai - half_count - rho_s;
    const long double width = record.compression_time - (rho_e - rho_s);
    const long double integral = ramps.IntegrateWithWidth(record.transm_id, t1s_tai, width);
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

}
