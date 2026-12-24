
#include <iostream>
#include <iomanip>
#include <fstream>
#include <set>
#include <algorithm>
#include <utility>
#include <cassert>
#include <stdexcept>

#include <math/matrix.hpp>
#include <resources/dsn.hpp>
#include <messenger/orbit.hpp>
#include <messenger/doppler.hpp>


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
	std::vector<ObservationReferenceRecord> records = ObservationFile().Records();  // NOTE(c++): only copy available	
	records.erase(records.begin() + 82);  // NOTE(data): remove very bad record
	std::vector<bool> mask(records.size(), true);
	long double t3_initial = TaiToTdb(records[0].t3_tai);
	for(size_t i = 0; i < records.size(); i++) {

		auto& record = records[i];
		auto hour = (TaiToTdb(record.t3_tai) - t3_initial) / 3600.0;
		
		if (hour >= 6 and hour <= 7 or hour >= 18 and hour <= 19)
			mask[i] = false;
	}
	
	std::erase_if(records, [&](const auto& elem) {
		auto hour = (TaiToTdb(elem.t3_tai) - t3_initial) / 3600.0;
		if (hour >= 6 and hour <= 7 or hour >= 18 and hour <= 19)
			return true;
		return false;
	});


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
	std::vector<double> delta_beta_scaled(6);
	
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
	const size_t STOP_AT_STEP = 5; 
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
		
		std::cerr << "ITERATION REPORT " << gls_step << " ============================================================== " << std::endl;
		
		// ------------------------------ STATISTIC ------------------------------
		size_t max_idx = 0;
		double max_r = 0;
		for (size_t i = 0; i < residuals.size(); ++i)
		    if (std::abs(residuals[i]) > max_r) { max_r = std::abs(residuals[i]); max_idx = i; }
			
		std::cerr << "max residual: idx=" << max_idx 
		          << " line="             << records[max_idx].line_number
		          << " obs_F2="           << records[max_idx].obs_F2
		          << " residual="         << residuals[max_idx] << std::endl;

		std::vector<double> abs_r;
		for (double r : residuals) abs_r.push_back(std::abs(r));
		std::sort(abs_r.begin(), abs_r.end());
		std::cerr << "abs residuals: min=" << abs_r.front() 
		          << " median=" << abs_r[abs_r.size()/2]
		          << " p99=" << abs_r[abs_r.size()*99/100]
		          << " max=" << abs_r.back() << std::endl;
		
		double residuals_norm = Norm(residuals);
		std::cerr << "residuals_norm=" << residuals_norm << std::endl;
		result_csv << gls_step << ' ' << residuals_norm << ' ' << residuals[max_idx] << ' ' << beta << std::endl;
				  
		// -----------------------------------------------------------------------
				   
		if (gls_step == STOP_AT_STEP) break;			
				   	
		prev_beta = beta;
		
		std::vector<double> scale(6);
		for (size_t j = 0; j < 6; ++j) {
		    double norm = 0;
		    for (size_t i = 0; i < A.GetRowCount(); ++i) norm += A(i, j) * A(i, j);
		    scale[j] = std::sqrt(norm);
		    if (scale[j] == 0) scale[j] = 1;
		}
		
		Mat A_scaled(A.GetRowCount(), 6);
		for (size_t i = 0; i < A.GetRowCount(); ++i)
		    for (size_t j = 0; j < 6; ++j)
		        A_scaled(i, j) = A(i, j) / scale[j];

		matrix_ops::Product(TransposeMatView(A_scaled), A_scaled, ATA);
		matrix_ops::CholeskyInverse(ATA, ATA_inverse);
		matrix_ops::Product(ATA_inverse, TransposeMatView(A_scaled), A_to_residuals);
		matrix_ops::Product(A_to_residuals, residuals, delta_beta_scaled);

		for (size_t j = 0; j < 6; ++j) delta_beta[j] = delta_beta_scaled[j] / scale[j];


		// ------------------------------ COMPUTATION RESULT  ------------------------------
		for (size_t i = 0; i < beta.size(); ++i) beta[i] = prev_beta[i] - delta_beta[i];
		std::cerr << "prev_beta         = " << prev_beta << std::endl;
		std::cerr << "scale             = " << scale << std::endl;	
		std::cerr << "delta_beta_scaled = " << delta_beta_scaled << std::endl;
		std::cerr << "delta_beta        = " << delta_beta << std::endl;
		std::cerr << "      beta        = " <<       beta << std::endl;
		std::cerr << std::endl;
		
		++gls_step;
	}
	
	std::cout << "See result in" << std::quoted(RESULT_PATH) << std::endl;
}
