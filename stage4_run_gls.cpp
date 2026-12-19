#include <iostream>

#include <math/matrix.hpp>


bool ShouldStop(size_t step) {
	static const size_t STOP_AT_STEP = 10; 
	return step == STOP_AT_STEP; 
}



int main() {
	
	// TODO: refactor stage3 F2 computations
	
	// var initial_state (beta) = ...
	
	size_t gls_step = 0;
		
	while (true) {
		// TODO: 
		// - compute orbit with given initial_state (k x 6 = k vector)
		// - save isochronic derivatives from RK  (k x 6 x 6 = k matrixes)
		// - interpolate ALL
		
		// TODO: 
		// - compare orbit with reference, aggregate
		
		// TODO:
		// - prepare to LT equation solving (i.e. interpolate current orbit, ...)
		// - compute model F2 (m numbers)
		// - save freq_t pairs (m * 2 numbers)
		
		// TODO: 
		// - compute F2 error, "r"
		
		// TODO: some logging, metrics to monitor a process
		
		if (ShouldStop(gls_step)) break;
		
		// TODO: compute matrix A (m x 6) via interpolated isochonic derivatives
		
		// TODO: add A^TA "fast" computation
		// TODO: add Choletsky inversion
		
		// TODO: perform a GLS step -> change initial_state
		
		++gls_step;
	}
	
	// TODO: out result
	// - final initial_state (=\beta)
	// - final "r"
	// - gls "history" as aggregated metrics
}
