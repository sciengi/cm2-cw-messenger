#ifndef MESSENGER_MODEL_HPP
#define MESSENGER_MODEL_HPP

#include <vector>
#include <math/matrix.hpp>

namespace messenger_model {

	/** @brief Expected size of state for messenger model. */
	inline constexpr size_t STATE_LEN = 6;
	inline constexpr size_t STATE_WITH_ISOCHRONIC_DERIVATIVES_LEN = STATE_LEN + 6 * 6;  // TODO: is it real??? Lots of zeros in formulas
	
	/** @brief Compute MESSENGER state vector derivative. */
	void Derivative(const std::vector<double>& state, double t, std::vector<double>& derivative);
	
	/** 
	* @brief Compute MEESENGER state and Isochronic derivative matrix.
	* @note See state vector formatters: #GetStatePartFrom and #GetIsochronicDerovativePartFrom
	*/
	void DerivativeWithIsochronicPart(const std::vector<double>& state, double t, std::vector<double>& derivative);
	
	// TODO: add state fromatters, i.e GetStateFrom -> span, GetIsochronicDerivativeFrom -> matrix
	
	/** 
	 * @brief Wrapper for cspice spkezr_c function.
	 * @note Suppose that cspice furnsh_c was called before.
	 */
	void GetBodyState(const char* target, std::vector<double>& state, const char* observer, double obs_et);
	
	void ExtendStateWithIsochronicPart(std::vector<double>& state);
}

#endif