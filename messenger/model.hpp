#ifndef MESSENGER_MODEL_HPP
#define MESSENGER_MODEL_HPP

#include <vector>

namespace messenger_model {

	/** @brief Expected size of state for messenger model. */
	inline constexpr size_t STATE_LEN = 6;
	
	/** @brief Compute MESSENGER state vector derivative. */
	void Derivative(const std::vector<double>& state, double t, std::vector<double>& derivative);
	
	/** 
	 * @brief Wrapper for cspice spkezr_c function.
	 * @note Suppose that cspice furnsh_c was called before.
	 */
	void GetBodyState(const char* target, std::vector<double>& state, const char* observer, double obs_et);
	
}

#endif