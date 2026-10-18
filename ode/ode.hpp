#ifndef ODE_HPP
#define ODE_HPP

#include <vector>
#include <functional>

/** @brief Interface for ordinary differential equation solvers. */
class IOdeSolver {
public:
	virtual void Step(double t) = 0;
	virtual ~IOdeSolver() = default;
};

/** @brief One-step 8th order Runge-Kutta method with fixed step. */
class RK8 : public IOdeSolver {
	
	// IDEA: 
	// - solver can obtain size of state by object reference (i.e state.size())
	// - solver store this reference and write result of Step() to it
	// - solver can once allocate memory for all temporary calculations on creation
	
	// NOTICE: solver exists while state vector exists
	
public:
	using state_t      = std::vector<double>;
	using derivative_f = std::function<void(const state_t& state, double t, state_t& derivative)>;

	state_t & state;
	derivative_f F;
	double delta;

	static constexpr size_t stages = 13;
	std::vector<state_t> k;
	state_t temp_state;

	
public:
	RK8(state_t& state, derivative_f derivative, double delta); 
	~RK8() = default;
	
	void Step(double t) override;

private:
	void updateTempState(size_t i);
};

#endif