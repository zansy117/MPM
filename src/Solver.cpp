#include<iostream>
#include <algorithm>
#include <array>
#include <iomanip>
#include <cmath>
#include<vector>
#include <stdexcept>
#include"mpm/Solver.h"

namespace MPM {
    void Solver::InitialParticles() {
        for(const auto& body : bodies){
            if (body.par_begin < 0 || body.par_end < body.par_begin || body.par_end > static_cast<int>(particles.size())) {
                throw std::out_of_range("Invalid body particle range");
            }

            if (body.mat < 0 || body.mat >= static_cast<int>(materials.size())) {
                throw std::out_of_range("Invalid body material index");
            }

            const auto& material = materials[body.mat];

            const double cp = material.WaveSpeed();
    
            for (int i = body.par_begin; i < body.par_end; ++i) {
                auto& pt = particles[i];
                pt.VOL = pt.mass / material.GetDensity();
                pt.sig_y = material.GetYield0();
                pt.cp = cp;
            }
        }
    }

    double Solver::SetDT(double DCell, double DTScale) const{
        if (materials.empty()) {
            throw std::invalid_argument("At least one material is required");
        }

        double dt = 1.0e6;

        for(const auto& material : materials) {
            const double cp = material.WaveSpeed();
            dt = std::min(DCell / cp, dt);
        }

        return DTScale * dt;         //计算步长
    }

    double Solver::UpdateDT(double DCell, double DTScale) const{
        double maxVp = 0.0;
        for (const auto& pt : particles) {
            for (int i = 0; i < 3; ++i) {
                maxVp = std::max(maxVp, std::abs(pt.VXp[i]));
            }
        }

        double dt = 1.0e6;

        for(const auto& material : materials) {
            const double cp = material.WaveSpeed();
            dt = std::min(DCell / (cp + maxVp), dt);
        }

        for (const auto& body : bodies) {
            if (materials[body.mat].GetEosType() != 2) continue;
            for (int p = body.par_begin; p < body.par_end; ++p) {
                dt = std::min(dt, DCell / (particles[p].cp + maxVp));
            }
        }

        return DTScale * dt;        //更新步长
    }   

    void Solver::calcEnergy(EnergyState& state)const {
        state.EngKineticPrev = state.EngKinetic;
        state.EngKinetic = 0.0;
        state.EngInternal = 0.0;
        state.Momentum[0] = state.Momentum[1] = state.Momentum[2] = 0.0;

        for(const auto& pt : particles) {
            state.Momentum[0] += pt.mass * pt.VXp[0];
            state.Momentum[1] += pt.mass * pt.VXp[1];
            state.Momentum[2] += pt.mass * pt.VXp[2];

            state.EngKinetic += 0.5 * pt.mass * (pt.VXp[0] * pt.VXp[0] + pt.VXp[1] * pt.VXp[1] + pt.VXp[2] * pt.VXp[2]);
            state.EngInternal += pt.ie;
        }
    }

    SimulationState Solver::RunSimulation(double DCell, double DTScale, double EndTime, MPM::StressUpdate method,
                                          const std::function<void(const SimulationState&)>& observe) {
        SimulationState state;
        calcEnergy(state.energy);
        state.dtNext = SetDT(DCell, DTScale);
        if (observe) observe(state);

        while (state.CurrentTime < EndTime) {
            const double predt = state.dtUsed; 
            state.dtUsed = state.dtNext;
            if(state.dtUsed + state.CurrentTime > EndTime) state.dtUsed = -state.CurrentTime + EndTime;
            const double nextTime = state.CurrentTime + state.dtUsed;

            if (!std::isfinite(nextTime) || nextTime <= state.CurrentTime) {
                throw std::runtime_error("Time step cannot advance simulation time");
            }

            ++state.istep;
            state.CurrentTime = nextTime;

            grid.AdvanceStep(particles, bodies, materials, state.dtUsed, predt, state.istep, method);
            calcEnergy(state.energy);

            state.dtNext = UpdateDT(DCell, DTScale);
            if (observe) observe(state);
        }

        return state;

    }
}