#pragma once
#include<array>
#include<vector>
#include"mpm/Material.h"

namespace MPM {

    enum class StressUpdate {
        USF,
        USL,
        MUSL
    };


    struct GridNodeProperty {
        double Mg = 0.0;
        std::array<double, 3> PXg{};
        std::array<double, 3> FXg{};
        std::array<bool, 3> Fix{};
        std::array<double, 3> GradMg{};
    };


    class Grid {
            
        public:

            explicit Grid(std::array<std::array<double, 2>, 3>& span, double dCell,const std::array<int, 6>& FixS = {}) 
                :Span(span), DCell(dCell) 
            {
                SetGridData();
                SetFixedNodes(FixS);
            }    

            void NShape(const std::array<double,3>& XN,int iter);

            void GridMomentumInitial(const std::vector<Particle>& particles);    

            void GridMomentumUpdate(const std::vector<Particle>& particles, const std::vector<Body>& bodies);

            void IntegrateMomentum(double dvt);

            void ParticlePositionUpdate(std::vector<Particle>& particles,double dt, double dvt);

            void ParticleStressUpdate(std::vector<Particle>& particles, const std::vector<Body>& bodies, const std::vector<Material>& materials, double dt);

            void AdvanceStep(std::vector<Particle>& particles, const std::vector<Body>& bodies, const std::vector<Material>& materials, double dt, double predt, int istep, StressUpdate method);

        private:
            static constexpr std::array<std::array<int, 3>, 8> SNX = {{
                {-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {1, 1, 1}, {-1, 1, 1} 
            }};

            double iJacobi;
            double iJacobi4;
            double DCell;

            std::array<double, 8> SHP{};
            std::array<std::array<double, 3>, 8> dNdX{};

            struct Cell {
                std::array<double, 3> Cxg{};
                std::array<int, 8> Nodeid{};
            };

            std::array<std::array<double, 2>, 3> Span;
            std::array<int, 3> NumCells{};
            std::array<int, 3> NumNodes{};
            std::vector<Cell> Cells;

            std::vector<GridNodeProperty> Nodes;

            std::array<std::vector<GridNodeProperty>, 2> BodyNodes;

            void MapBodyMomentum(const std::vector<Particle>& particles,
                                 const std::vector<Body>& bodies, bool mapMass);

            void SetGridData();

            int FindCell(const std::array<double, 3>& Xp) const;

            void SetFixedNodes(const std::array<int, 6>& FixS);

            static void ApplyBoundaryConditions(std::vector<GridNodeProperty>& nodes);
            static void IntegrateMomentum(std::vector<GridNodeProperty>& nodes, double dvt);
            void GridMomentumUpdate(const std::vector<Particle>& particles,
                                    const std::vector<Body>& bodies, bool useBodyNodes);
            void ParticlePositionUpdate(Particle& pt, const std::vector<GridNodeProperty>& nodes,
                                        double dt, double dvt);
            void ParticleStressUpdate(std::vector<Particle>& particles,
                                      const std::vector<Body>& bodies,
                                      const std::vector<Material>& materials,
                                      double dt, bool useBodyNodes);
            void ApplyBodyContact(double dvt, bool updateForce);
            
            void GridMomentumMUSL(const std::vector<Particle>& particles);

            void MapParticleMomentum(const std::vector<Particle>& particles, bool mapMass);
    };
    
}
