/* Program det_ex1 */
#include <cstdio>
#include <cspice/SpiceUsr.h>

int main() {
	SpiceDouble          m1     [3][3] = { {1.0,  2.0,  3.0},
                                        {4.0,  5.0,  6.0},
                                        {7.0,  8.0,  9.0} };

	SpiceDouble          m2     [3][3] = { {1.0,  2.0,  3.0},
                                        {0.0,  5.0,  6.0},
                                        {0.0,  0.0,  9.0} };
										
	std::printf( "Determinant of M1: %5.2f\n", det_c ( m1 ) );
	std::printf( "Determinant of M2: %5.2f\n", det_c ( m2 ) );
}