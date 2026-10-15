
// INPUT:
// const intial_time = 2455646.83 JD
// const run_until = 20h
// const method_step = 1m
// const size_t state_size = 6

// OUTPUT:
// RMS(model, reference)

// TEST: |RMS| <= 1700m

int main() {
	// TODO: initialize dynamic system by initial_time from ref_orbit
	// TODO: initialize state vector
	// TODO: initialize RK8 by state size (one memory allocation)
	// TODO: do N steps by RK8 -> state
	// TODO: eval RMS(state, ref_state) 
	// TODO: drop it on disk
	// NOTICE: 20h with 1m step is a ~9.4Kb RAM
	
	// TODO: upgrade "1"
	// TODO: upgrade "2"
}

