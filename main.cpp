#include<iostream>
#include <algorithm>
#include <array>
#include <iomanip>
#include <cmath>
#include<vector>
#include <stdexcept>
#include"mpm/Grid.h"


double ElasticWaveSpeed(const MPM::Material& material) {
    const double E = material.GetYoung();
    const double nu = material.GetPoisson();
    const double rho = material.GetDensity();

    return std::sqrt(E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu) * rho));
}     //声速

void InitialParticles(std::vector<MPM::Particle>& particles, const std::vector<MPM::Body>& bodies, const std::vector<MPM::Material>& materials) {
    for(const auto& body : bodies){
        if (body.par_begin < 0 || body.par_end < body.par_begin || body.par_end > static_cast<int>(particles.size())) {
            throw std::out_of_range("Invalid body particle range");
        }

        const auto& material = materials[body.mat];

        const double cp = (material.GetMatType() == 1) ? ElasticWaveSpeed(material) : 0.0;
    
        for (int i = body.par_begin; i < body.par_end; ++i) {
            auto& pt = particles[i];
            pt.VOL = pt.mass / material.GetDensity();
            pt.sig_y = material.GetYield0();
            pt.cp = cp;
        }
    }
}        

double SetDT(double DCell, double DTScale, const std::vector<MPM::Material>& materials){
    if (materials.empty()) {
        throw std::invalid_argument("At least one material is required");
    }

    double dt = 1.0e6;

    for(const auto& material : materials) {
        dt = std::min(DCell / ElasticWaveSpeed(material), dt);
    }

    return DTScale * dt;         //计算步长
}

double UpdateDT(double DCell, double DTScale, const std::vector<MPM::Material>& materials, const std::vector<MPM::Particle>& particles) {
    double maxVp = 0.0;
    for (const auto& pt : particles) {
        for (int i = 0; i < 3; ++i) {
            maxVp = std::max(maxVp, std::abs(pt.VXp[i]));
        }
    }

    double dt = 1.0e6;

    for(const auto& material : materials) {
        dt = std::min(DCell / (ElasticWaveSpeed(material) + maxVp), dt);
    }

    return DTScale * dt;        //更新步长
}

struct EnergyState {
    double EngKinetic = 0.0;
    double EngKineticPrev = 0.0;
    double EngInternal = 0.0;
    std::array<double, 3> Momentum{};
};

void calcEnergy(const std::vector<MPM::Particle>& particles, EnergyState& state) {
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

struct SimulationState {
    int istep = 0;
    double CurrentTime = 0.0;
    double dtUsed = 0.0;
    double dtNext = 0.0;
    EnergyState energy;
};


SimulationState RunSimulation(MPM::Grid& grid, std::vector<MPM::Particle>& particles, const std::vector<MPM::Body>& bodies,const std::vector<MPM::Material>& materials, double DCell, double DTScale, double EndTime, MPM::StressUpdate method) {
    SimulationState state;
    calcEnergy(particles, state.energy);
    state.dtNext = SetDT(DCell, DTScale, materials);

     while (state.CurrentTime <= EndTime) {
        const double predt = state.dtUsed; 
        state.dtUsed = state.dtNext;
        const double nextTime = state.CurrentTime + state.dtUsed;

        if (!std::isfinite(nextTime) || nextTime <= state.CurrentTime) {
            throw std::runtime_error("Time step cannot advance simulation time");
        }

        ++state.istep;
        state.CurrentTime = nextTime;

        grid.AdvanceStep(particles, bodies, materials, state.dtUsed, predt, state.istep, method);
        calcEnergy(particles, state.energy);

        state.dtNext = UpdateDT(DCell, DTScale, materials, particles);
    }

    return state;

}

int main()
{
    constexpr double DCell = 1.0;
    constexpr double DTScale = 0.12;
    constexpr double EndTime = 0.025;

    std::array<std::array<double, 2>, 3> span{{{0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}}};
    const std::array<int, 6> FixS{1, 0, 0, 0, 0, 0};
    MPM::Grid grid(span, DCell, FixS);

    const std::vector<MPM::Material> materials{{1, 1.0, 120.0, 0.25}};
    const std::vector<MPM::Body> bodies{{0, 0, 1}};
    std::vector<MPM::Particle> particles(1);
    particles.front().Xp = {0.5, 0.5, 0.5};
    particles.front().mass = 1.0;
    particles.front().FXp = {0.1, 0.0, 0.0};

    InitialParticles(particles, bodies, materials);
    const auto state = RunSimulation(grid, particles, bodies, materials,
                                     DCell, DTScale, EndTime, MPM::StressUpdate::USL);
    const auto& pt = particles.front();

    std::cout << std::setprecision(12)
              << "USL fixed-face tension\n"
              << "steps=" << state.istep << '\n'
              << "time=" << state.CurrentTime << '\n'
              << "dt_used=" << state.dtUsed << '\n'
              << "dt_next=" << state.dtNext << '\n'
              << "x=" << pt.Xp[0] << '\n'
              << "vx=" << pt.VXp[0] << '\n'
              << "sigma_xx=" << pt.sd[0] + pt.sm << '\n'
              << "kinetic_energy=" << state.energy.EngKinetic << '\n'
              << "internal_energy=" << state.energy.EngInternal << '\n';
    return 0;
}
