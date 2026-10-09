#include <iostream> 
#include <qd/qd_real.h> 

using std::cout; 
using std::endl; 

int main() { 
	unsigned int oldcw; 
	fpu_fix_start(&oldcw); // see notes on x86 machines below.
	
	qd_real a = "3.141592653589793238462643383279502884197169399375105820"; 
	dd_real b = "2.249775724709369995957"; 
	qd_real r; 
	
	r = sqrt(a * b + 1.0); 
	
	cout << "sqrt(a * b + 1) = " << r << endl; 
	
	fpu_fix_end(&oldcw); 
	return 0; 
} 