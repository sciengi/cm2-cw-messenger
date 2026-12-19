#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

#include <math/matrix.hpp>
#include <messenger/orbit.hpp>
#include <resources/dsn.hpp>
#include <messenger/doppler.hpp>

using namespace messenger;
using namespace doppler;

namespace {
struct Result {
    const ObservationReferenceRecord* record;
    long double model;
    long double residual;
    DopplerDetails details;
    std::array<long double, 6> row;
};

// Apply a first-order perturbation of the spacecraft position using Phi.
class PerturbedPosition : public IInterpolant {
public:
    PerturbedPosition(const ExtendedOrbit& orbit, std::size_t i,
                      std::size_t j, double delta)
        : orbit_(orbit), i_(i), j_(j), delta_(delta) {}

    double operator()(double t) override {
        return (*orbit_.position.components[i_])(t)
             + delta_ * (*orbit_.isochronic.components[6*i_ + j_])(t);
    }

private:
    const ExtendedOrbit& orbit_;
    std::size_t i_, j_;
    double delta_;
};

BodyPosition Perturb(const ExtendedOrbit& orbit, std::size_t j, double delta) {
    BodyPosition position;
    for (std::size_t i = 0; i < 3; ++i)
        position.components.push_back(
            std::make_unique<PerturbedPosition>(orbit, i, j, delta));
    return position;
}

void CheckARow(const Result& result, const RampFileParser& ramps,
               const ExtendedOrbit& orbit,
               const std::unordered_map<int, BodyPosition>& stations) {
    std::cout << "Finite-difference comparison, observation line "
              << result.record->line_number << '\n';
    std::cout << "column,eps,analytic,finite_difference,scaled_error,Fplus_minus_Fminus\n";
    constexpr std::array<double, 5> factors{0.1, 1.0, 10.0, 100.0, 1000.0};
    for (std::size_t j = 0; j < 6; ++j) {
        const long double a = result.row[j];
        for (double factor : factors) {
            const double eps = (j < 3 ? 0.01 : 1e-6) * factor;
            try {
                const auto plus = Perturb(orbit, j, eps);
                const auto minus = Perturb(orbit, j, -eps);
                const long double fp = ComputeModelF2(*result.record, ramps, plus, stations);
                const long double fm = ComputeModelF2(*result.record, ramps, minus, stations);
                const long double fd = -(fp - fm) / (2*eps);
                const long double err = std::abs(a - fd) /
                    std::max({1.0L, std::abs(a), std::abs(fd)});
                std::cout << j << ',' << eps << ',' << a << ',' << fd << ','
                          << err << ',' << fp - fm << '\n';
            } catch (const std::exception& e) {
                std::cerr << "Finite difference failed: column " << j
                          << ", eps " << eps << ": " << e.what() << '\n';
            }
        }
    }
}

} // namespace

int main() {
    const ObservationFile observations;
    const RampFileParser ramps;
    const auto& records = observations.Records();
    if (records.empty())
        throw std::runtime_error("No type 12 observations");

    long double first_tai = std::numeric_limits<long double>::infinity();
    long double last_tai = -std::numeric_limits<long double>::infinity();
    std::set<int> station_ids;
    for (const auto& record : records) {
        first_tai = std::min(first_tai, record.t3_tai - record.compression_time / 2);
        last_tai = std::max(last_tai, record.t3_tai + record.compression_time / 2);
        station_ids.insert(record.recv_id);
        station_ids.insert(record.transm_id);
    }

    constexpr double step = 60.0;
    const double initial_et = static_cast<double>(std::floor(TaiToTdb(first_tai) - 1860.0L));
    const long double end_et = TaiToTdb(last_tai) + 240.0L;
    const double duration_hours = static_cast<double>(
        std::ceil((end_et - initial_et) / step) * step / 3600);

    std::cout << "Observations: " << records.size() << '\n'
              << "Ramp records: " << ramps.Size() << std::endl;

    std::vector<double> beta(6);
    messenger_model::GetBodyState("MESSENGER", beta, "MERCURY", initial_et);
    const auto orbit = ComputeExtendedMessengerOrbit(beta, initial_et, step, duration_hours);
    const std::vector<int> ids(station_ids.begin(), station_ids.end());
    const auto stations = ComputeDsnPositions(ids, initial_et, step, duration_hours);

    std::vector<Result> results;
    results.reserve(records.size());
    std::size_t rejected = 0, outliers = 0;
    long double square_sum = 0;
    for (const auto& record : records) {
        try {
            DopplerDetails details{};
            const long double model = ComputeModelF2(
                record, ramps, orbit.position, stations, &details);
            const long double residual = record.obs_F2 - model;
            if (!std::isfinite(residual))
                throw std::runtime_error("Non-finite Doppler residual");

            // Same explicit outlier threshold as for the stage 3 residuals.
            if (std::abs(residual) > 1000.0L) {
                ++outliers;
                std::cerr << "Outlier: line " << record.line_number
                          << ", residual = " << residual << " Hz\n";
                continue;
            }

            const auto row = ComputeARow(record, orbit, stations, details);
            results.push_back({&record, model, residual, details, row});
            square_sum += residual * residual;
        } catch (const std::exception& e) {
            ++rejected;
            std::cerr << "Observation line " << record.line_number << ": "
                      << e.what() << '\n';
        }
    }

    if (results.empty())
        throw std::runtime_error("No valid A matrix rows");

    Mat A(results.size(), 6);
    for (std::size_t i = 0; i < results.size(); ++i)
        for (std::size_t j = 0; j < 6; ++j)
            A(i, j) = static_cast<double>(results[i].row[j]);

    std::filesystem::create_directories("check");
    std::ofstream out("check/stage4_A.csv");
    if (!out)
        throw std::runtime_error("Cannot open check/stage4_A.csv");
    out << std::setprecision(std::numeric_limits<long double>::max_digits10);
    out << "line_number,t3_tai,obs_F2,model_F2,residual,ft_s,ft_e,"
           "A0,A1,A2,A3,A4,A5\n";
    for (std::size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        out << r.record->line_number << ',' << r.record->t3_tai << ','
            << r.record->obs_F2 << ',' << r.model << ',' << r.residual << ','
            << r.details.ft_s << ',' << r.details.ft_e;
        for (std::size_t j = 0; j < 6; ++j)
            out << ',' << A(i, j);
        out << '\n';
    }

    std::cout << std::setprecision(10)
              << "A matrix: " << A.GetRowCount() << " x " << A.GetColCount() << '\n'
              << "Outliers: " << outliers << '\n'
              << "Rejected: " << rejected << '\n'
              << "RMS residual: " << std::sqrt(square_sum / results.size()) << " Hz\n"
              << "Output: check/stage4_A.csv\n";

    std::cout << "First A row:";
    for (std::size_t j = 0; j < 6; ++j) std::cout << ' ' << A(0, j);
    std::cout << '\n';

    // Test the observation derivative without integrating 12 more orbits.
    std::cout << std::scientific << std::setprecision(8);
    CheckARow(results.front(), ramps, orbit, stations);
    if (results.size() > 2)
        CheckARow(results[results.size()/2], ramps, orbit, stations);
    if (results.size() > 1)
        CheckARow(results.back(), ramps, orbit, stations);
    return 0;
}
