#include <iostream>
#include <cspice/SpiceUsr.h>

int main() {
	
	// const char*  KERNEL_PATH = "eph/de442t.bsp";
	const char*  KERNEL_PATH = "eph/msgr_final.bsp";
	furnsh_c(KERNEL_PATH);
	
	// TIP: in letter 2455646.83 JD is a ~2011 MAR 26 07:55:12.000 -> 354398178.186 ET/SEC
	// const double SECTION_START = 353701932.370; // 2011 MAR 18 06:31:06.184
	const double ET0 = 354398178.186;
	// const double SECTION_END   = 354659532.000; // ~2011 MAR 29 08:31:06.184, see brief
	
	const double STEP = 60.0; // sec
	const int STEP_COUNT = 20 * 60;
	
	std::cout 
		<< "# MESSENGER orbit relative Mercury with step " << STEP << "s for " << 20 << "h" 
		<< " in J2000 frame from " << ET0 << "ET/SEC" << std::endl;
	std::cout << "et x y z ux uy uz lt" << std::endl;
	
	double state[6];
	double et, lt;
	for (int i = 0; i < STEP_COUNT; ++i) {
		et = ET0 + i * STEP;
		
		spkezr_c("MESSENGER", et, "J2000", "NONE", "MERCURY", state, &lt);
		
		std::cout << et 
			<< ' ' << state[0]
			<< ' ' << state[1] 
			<< ' ' << state[2] 
			<< ' ' << state[3] 
			<< ' ' << state[4] 
			<< ' ' << state[5] 
			<< ' ' << lt 
			<< std::endl;
	}
}