#ifndef ODE_HPP
#define ODE_HPP

#include <vector>
#include <functional>

/** @brief Interface for ordinary differential equation solvers. */
class IOdeSolver {
public:
	virtual void Step(double delta) = 0;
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
	using derivative_f = std::function<void(const state_t& state, state_t& derivative)>;
	
public:
	RK8(state_t& state, derivative_f derivative); 
	~RK8();
	
	void Step(double delta) override;
};

#endif