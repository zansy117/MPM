#include<mpm/Grid.h>
#include<array>
#include <stdexcept>
#include<cmath>

namespace MPM {
    namespace {
        void ProjectContact(GridNodeProperty& a, GridNodeProperty& b, double massTol, double gradTol, double normalTol, double dvt, bool updateForce)
            {
                if (a.Mg <= massTol || b.Mg <= massTol) {
                    return;
            }

            const double gradA = std::hypot(a.GradMg[0], a.GradMg[1], a.GradMg[2]);
            const double gradB = std::hypot(b.GradMg[0], b.GradMg[1], b.GradMg[2]);
            if (gradA <= gradTol || gradB <= gradTol) {
                return;
            }

            std::array<double, 3> normal{};
            for (int k = 0; k < 3; ++k) {
                normal[k] = a.GradMg[k] / gradA - b.GradMg[k] / gradB;
            }

            const double length = std::hypot(normal[0], normal[1], normal[2]);
            if (length <= normalTol) {
                return;
            }

            // P 为现有 Fix 所定义的自由方向投影。
            // 固定方向的试探速度已由 ApplyBoundaryConditions 清零。
            std::array<double, 3> freeNormal{};
            double closingSpeed = 0.0;
            double freeNormalSquared = 0.0;
            for (int k = 0; k < 3; ++k) {
                normal[k] /= length;
                if (!a.Fix[k]) {
                    freeNormal[k] = normal[k];
                    closingSpeed += normal[k] * (a.PXg[k] / a.Mg - b.PXg[k] / b.Mg);
                    freeNormalSquared += normal[k] * normal[k];
                }
            }

            if (closingSpeed <= 0.0 || freeNormalSquared <= normalTol * normalTol) {
                return;
            }

            // 在自由节点上，freeNormal == normal，且 freeNormalSquared == 1。
            // 在受约束节点上，按 |P*n|² 修正冲量幅值，使法向相对速度归零。
            const double smallMass = std::fmin(a.Mg, b.Mg);
            const double largeMass = std::fmax(a.Mg, b.Mg);
            const double reducedMass = smallMass / (1.0 + smallMass / largeMass);
            const double impulseScale = -reducedMass * closingSpeed / freeNormalSquared;

            for (int k = 0; k < 3; ++k) {
                const double impulse = impulseScale * freeNormal[k];
                a.PXg[k] += impulse;
                b.PXg[k] -= impulse;

                // 首次投影后，原有 FLIP 更新会通过 FXg * dvt 传递该冲量。
                if (updateForce) {
                    const double contactForce = impulse / dvt;
                    a.FXg[k] += contactForce;
                    b.FXg[k] -= contactForce;
                }
            }   
        }

}







    void Grid::SetGridData() {
        if (DCell == 0.0) {
            throw std::invalid_argument("*** Error *** DCell must be defined !");
        }

        for(int i = 0; i < 3; ++i) {
            const double length = Span[i][1] - Span[i][0];

            if (length <= 0.0) {
                throw std::invalid_argument("*** Error *** SPX/SPY/SPZ must be defined !");
            }

            NumCells[i] = static_cast<int>(length / DCell + 0.5);
            NumNodes[i] = NumCells[i] + 1;
            Span[i][1] = Span[i][0] + NumCells[i] * DCell;
        }

        iJacobi = 2.0 / DCell;
        iJacobi4 = 0.125 * iJacobi;

        Cells.resize(NumCells[0] * NumCells[1] * NumCells[2]);
        Nodes.resize(NumNodes[0] * NumNodes[1] * NumNodes[2]);

        int ID = 0;

        for(int iz = 0; iz < NumCells[2]; ++iz) {
            for(int iy = 0; iy < NumCells[1]; ++iy) {
                for(int ix = 0; ix < NumCells[0]; ++ix) {
                    Cell& cell = Cells[ID++];

                    cell.Cxg[0] = Span[0][0] + (ix + 0.5) * DCell; 
                    cell.Cxg[1] = Span[1][0] + (iy + 0.5) * DCell; 
                    cell.Cxg[2] = Span[2][0] + (iz + 0.5) * DCell; 

                    for(int i = 0 ; i < 8; ++i) {
                        int xx = ix + (SNX[i][0] + 1) / 2; 
                        int yy = iy + (SNX[i][1] + 1) / 2; 
                        int zz = iz + (SNX[i][2] + 1) / 2; 

                        cell.Nodeid[i] = xx + (yy + zz * NumNodes[1]) * NumNodes[0];
                    }
                }
            }
        }
    }


    void Grid::NShape(const std::array<double,3>& XN,int iter) {
        for(int i = 0; i < 8; ++i) {
            double sx = 1.0 + SNX[i][0] * XN[0];
            double sy = 1.0 + SNX[i][1] * XN[1];
            double sz = 1.0 + SNX[i][2] * XN[2];

            if(iter == 0) SHP[i] = sx * sy * sz * 0.125;
            else {
                dNdX[i][0] = SNX[i][0] * sy * sz * iJacobi4;
                dNdX[i][1] = SNX[i][1] * sx * sz * iJacobi4;
                dNdX[i][2] = SNX[i][2] * sy * sx * iJacobi4;

                if(iter == 2) SHP[i] = sx * sy * sz * 0.125;
            }
        }
    }    
    
    
    int Grid::FindCell(const std::array<double, 3>& Xp) const{
        std::array<int, 3> ans;

        for(int i = 0; i < 3; ++i) {
            if(Xp[i] < Span[i][0] || Xp[i] > Span[i][1]) return -1;

            ans[i] = static_cast<int>((Xp[i] - Span[i][0]) / DCell);
        }

        int Id = ans[0] + (ans[1] + ans[2] * NumCells[1]) * NumCells[0];

        if(Id < 0 || Id >= Cells.size()) return -1;

        return Id;
    }

    void Grid::MapParticleMomentum(const std::vector<Particle>& particles, bool mapMass) {
        for(auto& node : Nodes) {
            for(int i = 0; i < 3; ++i) node.PXg[i] = 0;
            if(mapMass) node.Mg = 0;
        }

        for(auto& pt : particles) {
            int cellId = FindCell(pt.Xp);
            if(cellId < 0) continue;

            auto& cell = Cells[cellId];

            std::array<double, 3> xx{};
            for(int i = 0; i < 3; ++i) xx[i] = (pt.Xp[i] - cell.Cxg[i]) * iJacobi;

            NShape(xx, 0);

            for(int i = 0; i < 8; ++i) {
                auto& node = Nodes[cell.Nodeid[i]];

                for(int j = 0; j < 3; ++j) node.PXg[j] += pt.VXp[j] * SHP[i] * pt.mass;

                if(mapMass) node.Mg += SHP[i] * pt.mass;
            }
        }
    }

    
    void Grid::MapBodyMomentum(const std::vector<Particle>& particles,
                               const std::vector<Body>& bodies, bool mapMass) {
        if (bodies.size() != BodyNodes.size()) {
            throw std::invalid_argument("Contact P2G requires exactly two bodies");
        }

        for (std::size_t bodyId = 0; bodyId < BodyNodes.size(); ++bodyId) {
            auto& nodes = BodyNodes[bodyId];
            const auto& body = bodies[bodyId];
            if (mapMass) {
                nodes.assign(Nodes.size(), GridNodeProperty{});
                for (std::size_t i = 0; i < nodes.size(); ++i) {
                    nodes[i].Fix = Nodes[i].Fix;
                }
            } else {
                // MUSL reuses the mass and gradient from the initial P2G.
                for (auto& node : nodes) {
                    node.PXg = {};
                }
            }

            for (int p = body.par_begin; p < body.par_end; ++p) {
                const auto& pt = particles[p];
                const int cellId = FindCell(pt.Xp);
                if (cellId < 0) continue;

                const auto& cell = Cells[cellId];
                std::array<double, 3> local{};
                for (int k = 0; k < 3; ++k) {
                    local[k] = (pt.Xp[k] - cell.Cxg[k]) * iJacobi;
                }
                NShape(local, mapMass ? 2 : 0);

                for (int i = 0; i < 8; ++i) {
                    auto& node = nodes[cell.Nodeid[i]];
                    const double mass = pt.mass * SHP[i];
                    for (int k = 0; k < 3; ++k) {
                        node.PXg[k] += mass * pt.VXp[k];
                    }
                    if (mapMass) {
                        node.Mg += mass;
                        for (int k = 0; k < 3; ++k) {
                            node.GradMg[k] += pt.mass * dNdX[i][k];
                        }
                    }
                }
            }
        }
    }

    void Grid::GridMomentumInitial(const std::vector<Particle>& particles) {
       MapParticleMomentum(particles,true);
    }

    void Grid::GridMomentumUpdate(const std::vector<Particle>& particles, const std::vector<Body>& bodies) {
        GridMomentumUpdate(particles, bodies, false);
    }

    void Grid::GridMomentumUpdate(const std::vector<Particle>& particles,
                                  const std::vector<Body>& bodies, bool useBodyNodes) {
        for (auto& node : Nodes) node.FXg = {};
        for (std::size_t bodyId = 0; bodyId < bodies.size(); ++bodyId) {
            const auto& body = bodies[bodyId];
            auto& nodes = useBodyNodes ? BodyNodes[bodyId] : Nodes;
            if (useBodyNodes) {
                for (auto& node : nodes) node.FXg = {};
            }
            for(int k = body.par_begin; k < body.par_end; ++k) { 
                auto& pt = particles[k];
                int Cellid = FindCell(pt.Xp);
                if(Cellid < 0) continue;

                auto& cell = Cells[Cellid];

                std::array<double, 3> xx{};
                for(int i = 0; i < 3; ++i) xx[i] = (pt.Xp[i] - cell.Cxg[i]) *iJacobi;

                NShape(xx, 2);

                const double sxx = pt.sd[0] + pt.sm - pt.q;
                const double syy = pt.sd[1] + pt.sm - pt.q;
                const double szz = pt.sd[2] + pt.sm - pt.q;
                const double syz = pt.sd[3]; 
                const double sxz = pt.sd[4];
                const double sxy = pt.sd[5];

                for(int i = 0; i < 8; ++i) {
                    auto& node = nodes[cell.Nodeid[i]];
                    std::array<double, 3> f_int;

                    f_int[0] = -(sxx * dNdX[i][0] + sxy * dNdX[i][1] + sxz * dNdX[i][2]) * pt.VOL;
                    f_int[1] = -(sxy * dNdX[i][0] + syy * dNdX[i][1] + syz * dNdX[i][2]) * pt.VOL;
                    f_int[2] = -(sxz * dNdX[i][0] + syz * dNdX[i][1] + szz * dNdX[i][2]) * pt.VOL;

                    for(int j = 0; j < 3; ++j) node.FXg[j] += f_int[j] + (pt.FXp[j] + pt.mass * body.Gravp[j]) * SHP[i];
                }
            }
        }
    }

    void Grid::ApplyBoundaryConditions(std::vector<GridNodeProperty>& nodes) {
        for(auto& node : nodes) {
            for(int i = 0; i < 3; ++ i) {
                if(node.Fix[i]) {
                    node.FXg[i] = 0;
                    node.PXg[i] = 0;
                }
            }
        }
    }

    void Grid::IntegrateMomentum(double dvt) {
        IntegrateMomentum(Nodes, dvt);
    }

    void Grid::IntegrateMomentum(std::vector<GridNodeProperty>& nodes, double dvt) {
        for(auto& node : nodes) {
            for(int i = 0; i < 3; ++i) {
                node.PXg[i] += node.FXg[i] * dvt;
            }
        }

        ApplyBoundaryConditions(nodes);
    }        

    void Grid::ParticlePositionUpdate(std::vector<Particle>& particles, double dt, double dvt) {
        for (auto& pt : particles) {
            ParticlePositionUpdate(pt, Nodes, dt, dvt);
        }
    }

    void Grid::ParticlePositionUpdate(Particle& pt, const std::vector<GridNodeProperty>& nodes,
                                      double dt, double dvt) {
        pt.Xx = pt.Xp;

        int Cellid = FindCell(pt.Xp);
        if(Cellid < 0) return;
        auto& cell = Cells[Cellid];
        
        std::array<double, 3> xx{};
        for(int i = 0; i < 3; ++i) xx[i] = (pt.Xp[i] - cell.Cxg[i]) *iJacobi;

        NShape(xx,0);

        std::array<double, 3> vx{};
        std::array<double, 3> ax{};

        for(int i = 0; i < 8; ++i) {
            const auto& node = nodes[cell.Nodeid[i]];
            if(node.Mg <= 0) continue;

            for(int j = 0; j < 3; ++j) {
                vx[j] += SHP[i] * (node.PXg[j] / node.Mg);
                ax[j] += SHP[i] * (node.FXg[j] / node.Mg); 
            }
        }

        for(int i = 0; i < 3; ++i) {
            pt.Xx[i] = pt.Xp[i] + vx[i] * dt;
            pt.VXp[i] += ax[i] * dvt;
        }
    }

    void Grid::ParticleStressUpdate(std::vector<Particle>& particles, const std::vector<Body>& bodies, const std::vector<Material>& materials, double dt) {
        ParticleStressUpdate(particles, bodies, materials, dt, false);
    }

    void Grid::ParticleStressUpdate(std::vector<Particle>& particles, const std::vector<Body>& bodies,
                                    const std::vector<Material>& materials, double dt, bool useBodyNodes) {
        for (std::size_t bodyId = 0; bodyId < bodies.size(); ++bodyId) {
            const auto& body = bodies[bodyId];
            const auto& nodes = useBodyNodes ? BodyNodes[bodyId] : Nodes;
            for(int k = body.par_begin; k < body.par_end; ++k) {
                auto& pt = particles[k];
                int Cellid = FindCell(pt.Xp);
                if(Cellid < 0) continue;
                auto& cell = Cells[Cellid];
            
                std::array<double, 3> xx{};
                for(int i = 0; i < 3; ++i) xx[i] = (pt.Xp[i] - cell.Cxg[i]) *iJacobi;

                NShape(xx,1);

                std::array<double, 6> dinc{};
                std::array<double, 3> vort{};

                for(int i = 0; i < 8; ++i) {
                    const auto& node = nodes[cell.Nodeid[i]];
                    if(node.Mg <= 0) continue;

                    std::array<double, 3> vx{};
                    vx[0] = node.PXg[0] / node.Mg;
                    vx[1] = node.PXg[1] / node.Mg;
                    vx[2] = node.PXg[2] / node.Mg;

                    dinc[0] += vx[0] * dNdX[i][0];
                    dinc[1] += vx[1] * dNdX[i][1];
                    dinc[2] += vx[2] * dNdX[i][2];
                    dinc[3] += vx[1] * dNdX[i][2] + vx[2] *dNdX[i][1];
                    dinc[4] += vx[0] * dNdX[i][2] + vx[2] *dNdX[i][0];
                    dinc[5] += vx[0] * dNdX[i][1] + vx[1] *dNdX[i][0];

                    vort[0] += 0.5 * (vx[2] * dNdX[i][1] - vx[1] *dNdX[i][2]);
                    vort[1] += 0.5 * (vx[0] * dNdX[i][2] - vx[2] *dNdX[i][0]);
                    vort[2] += 0.5 * (vx[1] * dNdX[i][0] - vx[0] *dNdX[i][1]);

                }
            
                for(int i = 0; i < 6; ++i) dinc[i] *= dt;
                for(int i = 0; i < 3; ++i) vort[i] *= dt;

                materials[body.mat].Constitution(dinc, vort, pt, dt, DCell);
            }
        }
    }

    void Grid::SetFixedNodes(const std::array<int, 6>& FixS) {
        for(int iz = 0; iz < NumNodes[2]; ++iz) {
            for(int iy = 0; iy < NumNodes[1]; ++iy) {
                for(int ix = 0; ix < NumNodes[0]; ++ix) {
                    const int nodeId = ix + (iy + iz * NumNodes[1]) * NumNodes[0];

                    auto& fixed = Nodes[nodeId].Fix;
                    fixed.fill(false);

                    const std::array<int, 3> ii = {ix, iy, iz}; 

                    for(int dir = 0; dir < 3; ++dir) {
                        for(int side = 0; side < 2; ++side) {
                            if(ii[dir] != side * (NumNodes[dir] - 1)) continue;       //找到面上的点

                            if(FixS[2 * dir + side] == 1) fixed[0] = fixed[1] = fixed[2] = true;   //三个方向都固定
                            else if(FixS[2 * dir + side] == 2) fixed[dir] = true;
                        } 
                    }
                }
            }
        }
    }

    void Grid::GridMomentumMUSL(const std::vector<Particle>& particles) {
        MapParticleMomentum(particles, false);
        ApplyBoundaryConditions(Nodes);
    }

    void Grid::ApplyBodyContact(double dvt, bool updateForce) {
        constexpr double relativeTolerance = 1.0e-12;
        auto& nodesA = BodyNodes[0];
        auto& nodesB = BodyNodes[1];
        for (std::size_t i = 0; i < nodesA.size(); ++i) {
            auto& a = nodesA[i];
            auto& b = nodesB[i];
            const double massTol = relativeTolerance * std::fmax(a.Mg, b.Mg);
            const double gradTol = massTol / DCell;
            ProjectContact(a, b, massTol, gradTol, relativeTolerance, dvt, updateForce);
        }
    }

    void Grid::AdvanceStep(std::vector<Particle>& particles, const std::vector<Body>& bodies, const std::vector<Material>& materials, double dt, double predt, int istep, StressUpdate method){
        double dvt = dt * 0.5;
        if(istep > 1) dvt = (dt + predt) * 0.5;

        if (bodies.size() == BodyNodes.size()) {
            MapBodyMomentum(particles, bodies, true);
            if (method == StressUpdate::USF) {
                for (auto& nodes : BodyNodes) ApplyBoundaryConditions(nodes);
                ParticleStressUpdate(particles, bodies, materials, dt, true);
            }

            GridMomentumUpdate(particles, bodies, true);
            for (auto& nodes : BodyNodes) IntegrateMomentum(nodes, dvt);
            ApplyBodyContact(dvt, true);

            for (auto& pt : particles) pt.Xx = pt.Xp;
            for (std::size_t bodyId = 0; bodyId < bodies.size(); ++bodyId) {
                const auto& body = bodies[bodyId];
                for (int p = body.par_begin; p < body.par_end; ++p) {
                    ParticlePositionUpdate(particles[p], BodyNodes[bodyId], dt, dvt);
                }
            }

            if (method == StressUpdate::MUSL) {
                MapBodyMomentum(particles, bodies, false);
                for (auto& nodes : BodyNodes) ApplyBoundaryConditions(nodes);
                // This remap supplies the stress update, after the particle FLIP update.
                ApplyBodyContact(dvt, false);
            }
            if (method == StressUpdate::USL || method == StressUpdate::MUSL) {
                ParticleStressUpdate(particles, bodies, materials, dt, true);
            }
            for (auto& pt : particles) pt.Xp = pt.Xx;
            return;
        }

        GridMomentumInitial(particles);

        if(method == StressUpdate::USF) {
            ApplyBoundaryConditions(Nodes);
            ParticleStressUpdate(particles, bodies, materials, dt);
        }

        GridMomentumUpdate(particles, bodies);
        IntegrateMomentum(dvt);
        ParticlePositionUpdate(particles, dt, dvt);

        if(method == StressUpdate::MUSL) GridMomentumMUSL(particles);

        if(method == StressUpdate::USL || method == StressUpdate::MUSL) {
            ApplyBoundaryConditions(Nodes);
            ParticleStressUpdate(particles, bodies, materials, dt);
        }

        for (auto& pt : particles) {
            pt.Xp = pt.Xx;
        }
    }
}