#include "ode.hpp"
#include "dp8_coefficients.hpp"
#include <algorithm>
#include <stdexcept>
// TODO: implement RK8

RK8::RK8(state_t& state, derivative_f derivative, double delta) : state(state), F(derivative), delta(delta){
    if (delta < 0 || !F){
        throw std::invalid_argument("Неверные аргументы интегратора.");
    }

	k.resize(stages);

    for(size_t i = 0; i < stages; i++){
        k[i].resize(state.size());
    }

    temp_state.resize(state.size());
}

void RK8::updateTempState(size_t i){

    size_t n = temp_state.size();

    for(size_t j = 0; j < i; j++){
        double coeff = delta * a[i][j];
        for(size_t l = 0; l < n; l++){
            temp_state[l] += coeff * k[j][l];
        }
    }
}



void RK8::Step(double t) {

	for(size_t i = 0; i < stages; i++){
        temp_state = state;
        updateTempState(i);
        F(temp_state, t + c[i] * delta, k[i]);
    }
    
    for(size_t l = 0; l < temp_state.size(); l++){
        for(size_t j = 0; j < k.size(); j++){
            state[l] += delta * b[j] * k[j][l];
        }
    }
   
}