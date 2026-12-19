
// ----------------------------------------------------------------------------------
#include <iostream>
#include <iomanip>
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
// ----------------------------------------------------------------------------------

#include <cassert>

void ComputeHessianApprox(
	Mat& result, const std::vector<long double>& residuals, const std::vector<long double>& ft_s, const std::vector<long double>& ft_e, 
	std::vector<Mat> isochronic_derivatives) {
	
	assert(result.GetRowCount() == residuals.size() && result.GetColCount() == 6);
	assert(residuals.size() == isochronic_derivatives.size() == ft_s.size() == ft_e.size());
	// WARN:
	// - matrix class doesnt have per row iteration and etc...
	// - if it create more problem then helps, drop it
	// - op[] is a op() !!!!
	
	for (size_t i = 0; i < result.GetRowCount(); ++i) {
		for (size_t j = 0; j < result.GetColCount(); ++j) {
			result(i, j) = i + j; 
		}
	}
	
	// TIP: let residuals.size() be `m`, so result is a `m` x 6 matrix 
}


int main() {

	// TIP: based on main from stage3
	// PURPOSE: load F2 resources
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
	
	// TIP: based on RunStage3 function
	// TARGET IS: ORBIT -> F2 -> RESIDUALS
	constexpr double step = 60.0;
    constexpr double margin = 1800.0;

    const long double last_et = initial_et + std::floor(duration_hours * 3600 / step) * step - 2 * step;
    const long double safe_first_tai = TdbToTai(initial_et + margin);
    const long double safe_last_tai = TdbToTai(last_et);

	// ----------------------------------------------------------------------------------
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

	// ---------------------------------------------------------------------------------- 
	
	// TIP: obtain orbit	
    const auto spacecraft = ComputeMessengerOrbit<messenger_model::Derivative>(initial_et, step, duration_hours);
    const std::vector<int> ids(station_ids.begin(), station_ids.end());
    const auto stations = ComputeDsnPositions(ids, initial_et, step, duration_hours);

	// NOTE: remove line counting because its works fine in stage3
	
	// TIP: obtain F2 -> residuals
	std::vector<long double> f2_residuals(records.size());
    for (const auto* record : selected) {
        try {
            const long double model = ComputeModelF2(*record, ramps, spacecraft, stations);
            const long double error = record->obs_F2 - model;
            if (!std::isfinite(error))
                throw std::runtime_error("Non-finite Doppler residual");

			f2_residuals.push_back(error);
			
				
        } catch (const std::runtime_error& e) {
                std::cerr << "Observation line " << record->line_number << ": " << e.what() << '\n';
        }
    }
	// ----------------------------------------------------------------------------------
	
	std::vector<long double> ft_s(f2_residuals.size()), ft_e(f2_residuals.size());
	std::vector<Mat> isochronic_derivatives((f2_residuals.size()));
	
	Mat hessian_approx(f2_residuals.size(), 6);
	ComputeHessianApprox(hessian_approx, f2_residuals, ft_s, ft_e, isochronic_derivatives);
	
	std::cout << std::setprecision(std::numeric_limits<long double>::max_digits10);
	std::cout << "HESSIAN APPROX:" <<std::endl;
	for (size_t i = 0; i < hessian_approx.GetRowCount(); ++i) {
		for (size_t j = 0; j < hessian_approx.GetColCount(); ++j) {
			std::cout << hessian_approx(i, j) << ' '; 
		}
		std::cout << std::endl;
	}
}
