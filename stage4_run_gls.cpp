

#include <iostream>
#include <iomanip>
#include <fstream>
#include <set>
#include <algorithm>
#include <cassert>

#include <math/matrix.hpp>
#include <resources/dsn.hpp>
#include <messenger/orbit.hpp>
#include <messenger/doppler.hpp>
#include <stdexcept>

using namespace messenger;
using namespace doppler;


template<typename T>
T Norm(const std::vector<T>& v) {
	T result{};
	for (size_t i = 0; i < v.size(); ++i) result += v[i] * v[i];
	return result;
}

template<typename T>
std::ostream& operator<<(std::ostream& stream, const std::vector<T>& v) {
	if (!v.empty()) {
		for (size_t i = 0; i < v.size() - 1; ++i) stream << v[i] << ' ';
		stream << v.back();	
	}
	return stream;
}

template <typename TElement>
std::ostream& operator<<(std::ostream& stream, const IMatrixLike<TElement>& mat) {
    stream << "Matrix " << mat.GetRowCount() << 'x' << mat.GetColCount() << std::endl;
    for (size_t i = 0; i < mat.GetRowCount(); ++i) {
        for (size_t j = 0; j < mat.GetColCount(); ++j) {
            stream << mat(i, j) << ' ';
        }
        stream << '\n';
    }

    return stream;
}



int main() {
	
	const RampFileParser ramps;
	const std::vector<ObservationReferenceRecord> records = ObservationFile().Records();  // NOTE: only copy available
	
	long double first_tai = std::numeric_limits<long double>::infinity();
	long double last_tai = -std::numeric_limits<long double>::infinity();

	std::set<int> station_ids;
	for (const auto& record : records) {
	    first_tai = std::min(first_tai, record.t3_tai - record.compression_time / 2);
	    last_tai = std::max(last_tai, record.t3_tai + record.compression_time / 2);
	    station_ids.insert(record.recv_id);
	    station_ids.insert(record.transm_id);
	}	
	const std::vector<int> ids(station_ids.begin(), station_ids.end());

	
	const double step           = 60.0;
	const double initial_et     = static_cast<double>(std::floor(TaiToTdb(first_tai) - 1860.0L));  // FIXME: why not original point?
	const long double end_et    = TaiToTdb(last_tai) + 240.0L;
	const double duration_hours = static_cast<double>(
	    std::ceil((end_et - initial_et) / step) * step / 3600);
	// FIXME: why initial_et is double, end_et is long double???

	std::vector<double> prev_beta(6);
	std::vector<double> beta(6);
	std::vector<double> delta_beta(6);
	messenger_model::GetBodyState("MESSENGER", beta, "MERCURY", initial_et);
	
		
	std::vector<double> residuals(records.size());
	// using MatT = Matrix<long double>;
	Mat A(records.size(), 6);
	Mat ATA(6, 6);
	Mat ATA_inverse(6, 6);
	Mat A_to_residuals(6, records.size());
	
	const char* RESULT_PATH = "check/stage4_result.csv"; 
	std::ofstream result_csv(RESULT_PATH);
	if (!result_csv)
		throw std::runtime_error("Cannot open output CSV");
	result_csv << "gls_step residuals_norm residual_max beta" << std::endl;
	result_csv << std::setprecision(std::numeric_limits<long double>::max_digits10);
	
	std::cerr << "INITIAL_BETA: " << beta << std::endl;
	
	size_t gls_step = 0;
	const size_t STOP_AT_STEP = 1; 
	while (true) {
		const auto orbit = ComputeExtendedMessengerOrbit(beta, initial_et, step, duration_hours);
		const auto stations = ComputeDsnPositions(ids, initial_et, step, duration_hours);
		
		size_t row_index = 0;
		for (const auto& record : records) {
			try { 
				DopplerDetails details;
				const long double model = ComputeModelF2(record, ramps, orbit.position, stations, &details);
				residuals[row_index] = record.obs_F2 - model;  // FIXME: long double -> double implicit cast
				
				const auto row = ComputeARow(record, orbit, stations, details);
				for (size_t j = 0; j < A.GetColCount(); ++j) {
					if (!std::isfinite(row[j])) throw std::runtime_error("A matrix has a not finite value!");		
					A(row_index, j) = row[j];
				}
				++row_index;

		    } catch (const std::exception& e) {
		        std::cerr << "ERROR: on line " << record.line_number << ": " << e.what() << std::endl;
				throw e;  // = terminate a program
		    }
		}
		
		result_csv << gls_step << ' ' << Norm(residuals) << ' ' 
				   << *std::max_element(residuals.begin(), residuals.end()) << ' ' << beta << std::endl;
		
		if(gls_step > STOP_AT_STEP)
			break;
		
		std::cerr << "ITERATION REPORT ============================================================== " << gls_step << std::endl;
		
		/*
		for (size_t i = 0; i < 7; ++i) {
		    std::cerr << "A row " << i << ": ";
		    for (size_t j = 0; j < A.GetColCount(); ++j) std::cerr << A(i, j) << ' ';
		    std::cerr << std::endl;
		}
		*/
				
		prev_beta = beta;
		std::cerr << "prev_beta  = " << prev_beta << std::endl;
		
		matrix_ops::Product(TransposeMatView(A), A, ATA);  // NOTE: concrete for A^TA can make less computations
		// std::cerr << "ATA = " << std::endl << ATA << std::endl;
		
		matrix_ops::CholeskyInverse(ATA, ATA_inverse);
		// std::cerr << "ATA inverse = " << std::endl << ATA_inverse << std::endl;
		
		matrix_ops::Product(ATA_inverse, TransposeMatView(A), A_to_residuals);
		matrix_ops::Product(A_to_residuals, residuals, delta_beta);
		
		for (size_t i = 0; i < A_to_residuals.GetRowCount(); ++i) {
			for (size_t j = 0; j < A_to_residuals.GetColCount(); ++j) { 
				if (!std::isfinite(A_to_residuals(i, j))) {
					std::cerr << i << ' ' << j << std::endl;
					throw std::runtime_error("Found not finite value in A_to_residuals!");
				}
			}
		}
		
		for (size_t i = 0; i < beta.size(); ++i) beta[i] = prev_beta[i] - delta_beta[i];
		std::cerr << "delta_beta = " << delta_beta << std::endl;
		std::cerr << "      beta = " <<       beta << std::endl;	
		
		++gls_step;
	}
	
	std::cout << "See result in" << std::quoted(RESULT_PATH) << std::endl;
}
