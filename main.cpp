#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>
#include "mpm/Solver.h"

namespace {

void WriteTaylorFrame(const std::filesystem::path& path, const std::vector<MPM::Particle>& particles)
{
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create " + path.string());
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        << "<UnstructuredGrid><Piece NumberOfPoints=\"" << particles.size()
        << "\" NumberOfCells=\"" << particles.size() << "\">\n"
        << "<PointData Scalars=\"epeff\" Vectors=\"velocity\">\n"
        << "<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (const auto& p : particles) out << p.VXp[0] << ' ' << p.VXp[1] << ' ' << p.VXp[2] << '\n';
    out << "</DataArray>\n";
    const auto writeScalar = [&](const char* name, const char* type, auto value) {
        out << "<DataArray type=\"" << type << "\" Name=\"" << name << "\" format=\"ascii\">\n";
        for (const auto& p : particles) out << value(p) << '\n';
        out << "</DataArray>\n";
    };
    writeScalar("body_id", "Int32", [](const auto&) { return 0; });
    writeScalar("material_id", "Int32", [](const auto&) { return 0; });
    writeScalar("seqv", "Float64", [](const auto& p) { return p.Seqv; });
    writeScalar("epeff", "Float64", [](const auto& p) { return p.epeff; });
    out << "</PointData><Points>\n"
        << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (const auto& p : particles) out << p.Xp[0] << ' ' << p.Xp[1] << ' ' << p.Xp[2] << '\n';
    out << "</DataArray></Points><Cells>\n"
        << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < particles.size(); ++i) out << i << '\n';
    out << "</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < particles.size(); ++i) out << i + 1 << '\n';
    out << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < particles.size(); ++i) out << "1\n";
    out << "</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>\n";
    out.close();
    if (!out) throw std::runtime_error("Cannot finish " + path.string());
}

int RunTaylor(const char* path, const std::filesystem::path& output)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error(std::string("Cannot open ") + path);

    constexpr int particleCount = 21172;
    constexpr double dCell = 0.76;
    constexpr double young = 117.0e3;
    constexpr double plasticModulus = 425.0;

    std::string line;
    bool foundParticles = false;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        std::string keyword, kind;
        int body = 0, count = 0;
        if (row >> keyword >> kind >> body >> count &&
            keyword == "Particle" && kind == "point" && body == 1 &&
            count == particleCount) {
            foundParticles = true;
            break;
        }
    }
    if (!foundParticles) throw std::runtime_error("Missing Taylor.mpm particle section");

    std::vector<MPM::Particle> particles;
    particles.reserve(particleCount);
    while (particles.size() < particleCount && std::getline(input, line)) {
        std::istringstream row(line.substr(0, line.find('!')));
        int id = 0, material = 0;
        MPM::Particle particle;
        if (row >> std::ws && row.eof()) continue;
        if (!(row >> id >> material >> particle.mass >>
              particle.Xp[0] >> particle.Xp[1] >> particle.Xp[2]) ||
            id != static_cast<int>(particles.size()) + 1 || material != 1 ||
            !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
            !std::isfinite(particle.Xp[0]) || !std::isfinite(particle.Xp[1]) ||
            !std::isfinite(particle.Xp[2])) {
            throw std::runtime_error("Invalid Taylor.mpm particle row");
        }
        particle.VXp = {0.0, 0.0, -190.0};
        particles.push_back(particle);
    }
    if (particles.size() != particleCount) {
        throw std::runtime_error("Incomplete Taylor.mpm particle section");
    }

    std::array<std::array<double, 2>, 3> span{{
        {-11.4, 11.4}, {-11.4, 11.4}, {0.0, 26.6}
    }};
    MPM::Grid grid(span, dCell, {0, 0, 0, 0, 2, 0});
    const std::vector<MPM::Body> bodies{{0, 0, particleCount}};
    const std::vector<MPM::Material> materials{{
        5, 8.93e-3, young, 0.35, 2, 157.0, 0.0,
        {3940.0, 1.49, 1.96, 0.0}, 0.0, 0.0,
        plasticModulus, 1.0, 0.0, 1.0e-3
    }};

    MPM::Solver solver(grid, particles, bodies, materials);
    solver.InitialParticles();
    constexpr double endTime = 0.08;
    constexpr double outputInterval = 0.008;
    std::filesystem::create_directories(output);
    const auto pvdPath = output / "taylor.pvd";
    std::ofstream pvd(pvdPath);
    if (!pvd) throw std::runtime_error("Cannot create " + pvdPath.string());
    pvd.imbue(std::locale::classic());
    pvd << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\"><Collection>\n";

    double nextOutput = 0.0;
    const auto observe = [&](const MPM::SimulationState& frame) {
        if (frame.CurrentTime < nextOutput && frame.CurrentTime < endTime) return;
        const std::string name = "particles_" + std::to_string(frame.istep) + ".vtu";
        WriteTaylorFrame(output / name, particles);
        // The solver uses milliseconds for this deck, while the PVD records seconds.
        pvd << "<DataSet timestep=\"" << frame.CurrentTime * 1.0e-3
            << "\" group=\"\" part=\"0\" file=\"" << name << "\"/>\n";
        do { nextOutput += outputInterval; } while (nextOutput <= frame.CurrentTime);
    };

    const auto state = solver.RunSimulation(dCell, 0.8, endTime, MPM::StressUpdate::MUSL, observe);
    pvd << "</Collection></VTKFile>\n";
    pvd.close();
    if (!pvd) throw std::runtime_error("Cannot finish " + pvdPath.string());
    std::cout << "pvd=" << pvdPath.string() << '\n';
    std::cout << "Taylor bar (simplified JC, EOS 2)\n"
              << "particles=" << particles.size() << '\n'
              << "steps=" << state.istep << '\n'
              << "time_ms=" << state.CurrentTime << '\n';
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 1) {
        if ((argc != 3 && argc != 4) || std::string(argv[1]) != "--taylor") {
            std::cerr << "Usage: mpm [--taylor path/to/Taylor.mpm [output-dir]]\n";
            return 1;
        }
        try {
            return RunTaylor(argv[2], argc == 4 ? argv[3] : "taylor_vtu");
        } catch (const std::exception& error) {
            std::cerr << error.what() << '\n';
            return 1;
        }
    }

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

    MPM::Solver solver(grid, particles, bodies, materials);
    solver.InitialParticles();
    const auto state = solver.RunSimulation(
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
