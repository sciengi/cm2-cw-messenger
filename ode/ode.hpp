#ifndef ODE_HPP
#define ODE_HPP

#include <cstddef>
#include <functional>
#include <vector>

#include <math/matrix.hpp>

class IOdeSolver {
public:
    virtual void Step(double t, double step) = 0;
	virtual void GetIsochronicDerivative(Mat& result) = 0;
    virtual ~IOdeSolver() = default;
};

class RK8 : public IOdeSolver {
public:
    using state_t = std::vector<double>;
    using derivative_f = std::function<void(const state_t&, double, state_t&)>;

    RK8(state_t& state, derivative_f derivative);
    void Step(double t, double step) override;
	void GetIsochronicDerivative(Mat& result) override;
	
private:
    void UpdateTempState(std::size_t stage, double step);

    state_t& state_;
    derivative_f derivative_;
    const std::size_t dimension_;
    std::vector<state_t> stageDerivatives_;
    state_t tempState_;
};

#endif
