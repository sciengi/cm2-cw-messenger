#include <iostream>

const size_t STOP_AT_STEP = 10;

bool ShouldStop(size_t step) { return step == STOP_AT_STEP; }

int main() {
	
	// var initial_state (beta) = ...
	
	size_t gls_step = 0;
	
	while (true) {
		// TODO: 
		// - compute orbit with given initial_state (k points)
		// - save isochronic derivatives from RK 
		
		// TODO: 
		// - compute pos_errors (k x 1)
		// - log them?
		
		// TODO: 
		// - compute model F2
		// - save freq_t pairs
		
		// TODO: 
		// - compute freq_errors (k x 1)
		// - log them?
		
		if (ShouldStop(gls_step)) break;
		
		// TODO: compute matrix A (k x 6)
		
		// TODO: perform a GLS step -> change initial_state
		
		++gls_step;
	}
	
}
