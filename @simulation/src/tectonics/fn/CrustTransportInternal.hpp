#pragma once

#include "core/service/Workers.hpp"
#include "hydrology/type/RiverExchange.hpp"
#include "tectonics/type/CrustTransportGeometry.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::tectonics {

inline constexpr double MaxTransportOutflow = 0.7;

inline double ctFlerp(double a, double b, double t) { return std::fma(t, b - a, a); }

enum CoreHost : std::size_t {
    Felsic = 0, Basalt = 1, FelsicSediment = 2, BasaltSediment = 3, Residue = 4, Lid = 5, CoreHostCount = 6
};

// Single 64-byte cache-line double reconstruction stencil per cell:
// [0..5] = CoreHost densities (m), [6] = damage (0..1), [7] = cratonKeel (0..1).
struct alignas(64) CellStencil {
    double v[8]{};
};
static_assert(sizeof(CellStencil) == 64);

using CoreStocks = std::array<double, CoreHostCount>;

struct CoreTracers {
    double ageMoment{};
    double damageMoment{};
    double faultSlipMoment{};
    double cratonMoment{};
    double shallowWater{};
    double buriedWater{};
};

struct ColumnCore {
    CoreStocks stock{};
    CoreTracers tracers{};
};
static_assert(sizeof(ColumnCore) == 96);

struct ColumnMelt {
    std::array<double, 3> volume{};
    std::array<double, 3> enthalpy{};
    std::array<double, 3> water{};
    std::array<double, 3> carbonMol{};
};
static_assert(sizeof(ColumnMelt) == 96);

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

struct CrustTransportWorkspace {
    std::vector<ColumnCore> stateCore, nextStateCore;
    std::vector<ColumnMelt> stateMelt, nextStateMelt;
    std::vector<uint8_t> cellHasMelt, nextCellHasMelt;
    std::vector<CellStencil> stencil, nextStencil;
    std::vector<std::array<double, 3>> meltDens, nextMeltDens;
    std::vector<double> faultVal, nextFaultVal;
    std::vector<ColumnCore> remCore;
    std::vector<ColumnMelt> remMelt;
    std::vector<ColumnCore> shippedCore;
    std::vector<ColumnMelt> shippedMelt;
    std::vector<uint8_t> edgeHasMelt;
    std::vector<double> outflow;
    std::vector<Sweep> sweeps;
    std::vector<hydrology::RiverExchange> nextExchange;
    std::vector<double> blockFastest;
};

template <class Work>
inline void forTransportCells(const grid::IcoGrid& grid, core::Workers* workers, const Work& work) {
    if (workers && grid.cells >= 2048) {
        const int grain = grid.cells <= 8192 ? 256 : 512;
        workers->parallelFor(grid.cells, work, grain);
    } else {
        work(0, grid.cells);
    }
}

void computeStencilGradients8(const CellStencil& meanS,
                              const CellStencil* __restrict stencils,
                              const int32_t* __restrict nbrs,
                              const CrustTransportGeometry::Face* __restrict faces,
                              uint8_t deg,
                              double* __restrict slopeX, double* __restrict slopeY,
                              double* __restrict lo, double* __restrict hi);

std::shared_ptr<const CrustTransportGeometry> makeCrustTransportGeometry(
    std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers);

struct OutgoingFaces {
    int count{};
    int face[6]{};
    int edge[6]{};
    double area[6]{};
    double frac[6]{};
    double x[6]{};
    double y[6]{};
    double sweptFraction{};
    double unsweptArea{};
};

double shipExtensiveFaces(const OutgoingFaces& out, const CrustTransportGeometry::Face* faces,
                          const int32_t* nbrs, const CellStencil* stencils, uint8_t deg,
                          double st, double m, double sx, double sy, double low, double high,
                          bool isFelsic, double* paidOut);

void shipMeltColumn(std::size_t idx, const OutgoingFaces& out,
                    const CrustTransportGeometry::Face* faces, const int32_t* nbrs,
                    uint8_t deg, CrustTransportWorkspace& ws);

void shipColumn(const grid::IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip);

void packAndBuildTransportSweeps(const planet::Planet& planet, const grid::IcoGrid& mesh,
                                 const CrustTransportGeometry& geometry, std::span<const double> flux,
                                 double dtYears, double step, int steps, bool limitOutflow,
                                 bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip,
                                 core::Workers* workers, CrustTransportWorkspace& ws);

void gatherTransportStep(planet::Planet& planet, const grid::IcoGrid& mesh,
                         const CrustTransportGeometry& geometry,
                         const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                         bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip,
                         bool withExchange, bool finalStep, core::Workers* workers, CrustTransportWorkspace& ws);

} // namespace derivean::tectonics
