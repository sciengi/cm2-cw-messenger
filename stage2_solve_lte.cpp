
/**
 * @file 
 * @brief Stage 2: solution of Light-Time equations
 */

#include <iostream>
#include <vector>

#include <interpolation/cubic_spline.hpp>


using BodyPosition = CompositeInterpolant;

double SolveLightTimeEquation(
	double observation_time,
	const BodyPosition& observer_body_pos,
	const BodyPosition& emission_body_pos,
	size_t iter_count
) {
	// TODO: implement it
	// TODO: add relativistic, #16
	
	return 0.0;
}

// TODO: move stage1 to function, use it here -> ComputeRawMessengerStates...

BodyPosition ComputeMessengerOrbit(/* ... */) {
	
	// TODO: add flag to return reative SSB or Mercury
	// TODO: call stage1 -> move to function
	// TODO: create on heap interpolants for each position coordinate
	// TODO: return CompositeInterpolant
	
	return {};
}

BodyPosition ComputeDsnPosition(/* ... */) {
	
	// TODO: read a file (add RAII class for this) -> DSN in TF
	// TODO: get transition matrix from SOFA: TF -> CF
	
	// TODO: apply it, interpolate each vector component, #13
	
	// TODO: add EOP2 correction (add RAII class to read and preprocess info, interpolate data in it), #14
	// TODO: add DSN shift correction, #15
	 
	return {};	
}

int main() {

	const double MES_INITIAL_ET = 354398178.186; // 2455646.83 JD
	const double MES_ET_STEP    = 60.0;          // sec
	const double MES_RUN_HOURS  = 20.0;		
	auto messenger_pos = ComputeMessengerOrbit(/* ... */); // SSB
	
	const char* DSN_INFO_FILE = "eph/stations_19jul2013.txt";
	const char* EOP2_FILE     = "eph/eop2.txt";
	auto dsn_pos       = ComputeDsnPosition(/* ... */);  // SSB

	const double LTE_INITIAL_ET = MES_INITIAL_ET; // WARN: add an offset +smth
	const double LTE_RUN_HOURS  = MES_RUN_HOURS;  // WARN: add an offset like -1h
	const double LTE_ET_STEP    = 60.0;           // sec 
	const size_t LTE_ITER_COUNT = 7;
	
	std::cout << "t3 t2 t1" << std::endl;
	
	double t3, t2, t1;
	for (size_t i = 0; i < LTE_RUN_HOURS * 60 * 60 / LTE_ET_STEP; ++i) {
		
		t3 = LTE_INITIAL_ET + i * LTE_ET_STEP; 
		// NOTE: in stage3 we will fetch t3 from a file with F2 observations
		
		t2 = SolveLightTimeEquation(t3, dsn_pos, messenger_pos, LTE_ITER_COUNT);
		t1 = SolveLightTimeEquation(t2, messenger_pos, dsn_pos, LTE_ITER_COUNT);
		
		std::cout << t3 << ' ' << t2 << ' ' << t1 << std::endl; 
	}
	
	// TODO: plot times by python script -> defence of stage, #17
}
