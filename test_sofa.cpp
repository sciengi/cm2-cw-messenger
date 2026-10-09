#include <sofa.h>
#include <cstdio>

/* radians to degrees */
#define R2D 57.2957795 
/* Earth radius in km */
#define RKM 6375.0     

int main () {
	/* Longitudes and latitudes (radians) for London and Sydney. */
	double al = -0.2/R2D, bl = 51.5/R2D, as = 151.2/R2D, bs = -33.9/R2D;
	
	/* Great-circle distance and initial heading. */
	std::printf ( "%5.0f km,%4.0f deg\n", iauSeps(al,bl,as,bs)*RKM, iauPas(al,bl,as,bs)*R2D );	
}