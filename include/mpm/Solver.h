#pragma once

#include <functional>

#include"mpm/Grid.h"

namespace MPM {
    struct EnergyState {
        double EngKinetic = 0.0;
        double EngKineticPrev = 0.0;
        double EngInternal = 0.0;
        std::array<double, 3> Momentum{};
    };

    struct SimulationState {
        int istep = 0;
        double CurrentTime = 0.0;
        double dtUsed = 0.0;
        double dtNext = 0.0;
        EnergyState energy;
    };

    class Solver {
        public:
            Solver(Grid& grid, std::vector<Particle>& particles, const std::vector<Body>& bodies, const std::vector<Material>& materials)
                : grid(grid), particles(particles), bodies(bodies), materials(materials){
            }

            void InitialParticles();

            SimulationState RunSimulation(double DCell, double DTScale, double EndTime, StressUpdate method,
                                          const std::function<void(const SimulationState&)>& observe = {});

        private:
            Grid& grid;
            std::vector<Particle>& particles;
            const std::vector<Body>& bodies;
            const std::vector<Material>& materials;

            double SetDT(double DCell, double DTScale) const;

            double UpdateDT(double DCell, double DTScale) const;

            void calcEnergy(EnergyState& state) const;
    };

}