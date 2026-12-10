
/**
 * @file
 * @brief Stage3: computed F2 that occurs on some Messenger orbit, compared with reference
 */

#include <vector>
#include <iostream>
#include <unordered_set>

#include <messenger/orbit.hpp>
#include <resources/dsn.hpp>
 
// NOTE(develop): See stage2_solve_lte.cpp CompareWithReference: same logic, other t3 source (Light-Time reference -> observed F2 on some t3)


struct ObservationReferenceRecord {
	double t3;
	double obs_F2;
	double freq_ref;
	// ...
};

std::vector<ObservationReferenceRecord> ReadObservationFile(const char* path = "./eph/obs_4.txt") {
	
	// TODO: open a file
	// TODO: filter by type field, ramp_flag
	// TODO: cast data fields
	
}

struct RampFileRecord {
	// ...
};

/** @brief Read a ramp file and give access to all ramps that covered by given interval. */
struct RampFileParser {
	
	std::vector<RampFileRecord> data;
	
	RampFileParser(const char* path = "./eph/ramps_4.txt") {
		
		// TODO: open a file
		// TODO: cast data fields
		
	}
	
	void GetCoveredRamps(double start_time, double end_time, std::vector<RampFileRecord>& result) {
		
		// TODO: change double type for a time???
		// TODO: bin search in data
		// TODO: fill given vector by records / records const references
		
	}
	
};

double ComputeModelF2(double t_pivot, double freq_ref /* ... */) {
	
	// TODO: find t1s, t1e by LTE
	// TODO: get ramps, add shift
	// TODO: compute integral by procedure
	
}

int main() {

	std::vector<ObservationReferenceRecord> observations = ReadObservationFile();
	RampFileParser ramps{};
	
	// ------------------------------------- FOR LIGHT-TIME EQUATIONS
	const double INITIAL_ET     = 354398178.186;  // 2455646.83 JD
	const double STEP_SECONDS   = 60.0;
	const double DURATION_HOURS = 20.0;
	
	const auto messenger = ComputeMessengerOrbit(INITIAL_ET, STEP_SECONDS, DURATION_HOURS);
	
	std::unordered_map<int, BodyPosition> stations;
	{
		std::vector<int> ids = { 12, 13 };  // WARN: compile test only
		/*
		std::unordered_set<int> seen_ids;
		for (auto& record : observations) {
			if (!seen_ids.contains(record.station_id)) {
				ids.push_back(record.station_id);
				seen_ids.emplace(record.station_id);  // TODO: match field in file
			}
		}
		*/ // From stage2_solve_lte.cpp
		
		// REFACTOR: do it for all DSN stations in a file???
		
		stations = ComputeDsnPositions(ids, INITIAL_ET, STEP_SECONDS, DURATION_HOURS);
	}
	// -------------------------------------
	
	std::vector<double> error; error.reserve(observations.size());
	for (auto& record : observations) {
		double model_F2 = ComputeModelF2(record.t3, record.freq_ref /* Tc, ... */ /* lte stuff */);
		error.push_back(record.obs_F2 - model_F2);
	}
	
	for (auto& e : error) std::cout << e << '\n';
	std::cout << std::flush;
}
