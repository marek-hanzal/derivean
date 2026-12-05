#pragma once

#include "core/service/Workers.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "tectonics/type/CrustTransportGeometry.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::tectonics {

inline constexpr double MaxTransportOutflow = 0.7;
// Default Wentworth 4-class (clay, silt, sand, gravel) cover partitions matching hydrology/fn/FluvialGrainLoad.hpp.
inline constexpr std::array<double, 4> DefaultFelsicCoverGrainShare{0.25, 0.50, 0.20, 0.05};
inline constexpr std::array<double, 4> DefaultBasaltCoverGrainShare{0.35, 0.45, 0.15, 0.05};

inline double ctFlerp(double a, double b, double t) { return std::fma(t, b - a, a); }

struct TransportFeatures {
    bool hasLid{};
    bool hasAltered{};
    bool hasMelt{};
    bool hasCraton{};
    bool hasFaultSlip{};
    bool hasFabric{};
    bool hasFelsicGrainShares{};
    bool hasBasaltGrainShares{};
    bool hasReactiveCa{};
    bool hasUnderplate{};
};

struct StrataShipFracs {
    double felsicSed{};
    double basaltSed{};
    double felsicRock{};
    double basaltRock{};
    double fallback{};
    bool drainAll{};
    bool drainFelsicSed{};
    bool drainBasaltSed{};
    bool drainFelsicRock{};
    bool drainBasaltRock{};
};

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
    double sedimentPoreWater{};
    double granulite{};
    double reactiveSeafloorCa{};
};

struct ColumnCore {
    CoreStocks stock{};
    CoreTracers tracers{};
};
static_assert(sizeof(ColumnCore) == 120);

struct ColumnMelt {
    std::array<double, 3> volume{};
    std::array<double, 3> enthalpy{};
    std::array<double, 3> water{};
    std::array<double, 3> carbonMol{};
};
static_assert(sizeof(ColumnMelt) == 96);

struct ColumnFabricCore {
    NematicTensor nematic{};
    double thrustMoment{};
    double normalMoment{};
    double strikeSlipMoment{};
    double currentBurialMoment{};
    double peakBurialMoment{};
    double peakPressureMoment{};
    double peakTempMoment{};
    double exhumationMoment{};
    double volcanicEdificeMoment{};
    double coastalRetreatMoment{};
    double erodedStrataTopMoment{};
    std::array<double, 5> faciesMoment{};
    geometry::Vec3 sourceNormal{};
    double tagSupport{};
    uint32_t truncatedUnitId{};
    float truncatedAgeYears{-1.0f};
    BoundaryClass boundary{BoundaryClass::None};
    TectonicRegime regime{TectonicRegime::Oceanic};
    uint8_t familyCount{};
    uint8_t strataCount{};
};

struct ColumnFabricMemory {
    std::array<StructuralFamily, MaxStructuralFamilies> families{};
    std::array<double, MaxStructuralFamilies> familyWeight{};
    std::array<StratigraphicUnit, MaxStratigraphicUnits> strata{};
    std::array<double, MaxStratigraphicUnits> strataWeight{};
};

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

struct CrustTransportWorkspace {
    std::vector<ColumnCore> stateCore, nextStateCore;
    std::vector<ColumnMelt> stateMelt, nextStateMelt;
    std::vector<ColumnFabricCore> stateFabricCore, nextStateFabricCore;
    std::vector<ColumnFabricMemory> stateFabricMem, nextStateFabricMem;
    std::vector<uint8_t> cellHasMelt, nextCellHasMelt;
    std::vector<uint8_t> cellFabricActive;
    std::vector<CellStencil> stencil, nextStencil;
    std::vector<std::array<double, 3>> meltDens, nextMeltDens;
    std::vector<double> faultVal, nextFaultVal;
    std::vector<ColumnCore> remCore;
    std::vector<ColumnMelt> remMelt;
    std::vector<ColumnFabricCore> remFabricCore;
    std::vector<ColumnFabricMemory> remFabricMem;
    std::vector<ColumnCore> shippedCore;
    std::vector<ColumnMelt> shippedMelt;
    std::vector<ColumnFabricCore> shippedFabricCore;
    std::vector<ColumnFabricMemory> shippedFabricMem;
    std::vector<std::array<double, 4>> stateFelsicGrainVol, nextStateFelsicGrainVol;
    std::vector<std::array<double, 4>> remFelsicGrainVol, shippedFelsicGrainVol;
    std::vector<std::array<double, 4>> stateBasaltGrainVol, nextStateBasaltGrainVol;
    std::vector<std::array<double, 4>> remBasaltGrainVol, shippedBasaltGrainVol;
    std::vector<double> stateUnderplateMoment, nextStateUnderplateMoment;
    std::vector<double> remUnderplateMoment, shippedUnderplateMoment;
    std::vector<uint8_t> edgeHasMelt;
    std::vector<double> outflow;
    std::vector<Sweep> sweeps;
    std::vector<SurfaceExchange> nextExchange;
    std::vector<double> blockFastest;
};

template <class Work>
inline void forTransportCells(const grid::IcoGrid& grid, core::Workers* workers, const Work& work) {
    if (workers && grid.cells >= 2048) {
        workers->parallelFor(grid.cells, work, 256);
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

void packFabricCell(const CellFabric& cell, geometry::Vec3 cellNormal,
                    double support, double cellArea,
                    ColumnFabricCore& outCore, ColumnFabricMemory& outMem);
void shipFabricColumn(std::size_t idx, const OutgoingFaces& out,
                      const ColumnCore& donorCol, const ColumnCore& remCol,
                      const ColumnCore* outBuf, double donorSupport, double remSupport,
                      bool hasLid, CrustTransportWorkspace& ws);
void gatherFabricColumn(const grid::IcoGrid& mesh, int cell, bool stationary,
                        double support, bool finalStep,
                        CrustTransportWorkspace& ws, CellFabric* outFinal);
void splitFabricMemoryShare(const ColumnFabricMemory& initialMem, ColumnFabricMemory& remMem,
                            ColumnFabricMemory& outMem, uint8_t familyCount, uint8_t strataCount,
                            double familyFrac, const StrataShipFracs& strataFracs,
                            std::array<double, MaxStratigraphicUnits>* remStrataF = nullptr,
                            std::array<double, MaxStratigraphicUnits>* remStrataB = nullptr);
void mergeFabricMemoryInto(ColumnFabricMemory& dstMem, uint8_t& dstFamCount, uint8_t& dstStrataCount,
                           std::array<geometry::Vec3, MaxStructuralFamilies>& dstFamNormals, uint8_t& cachedNormalCount,
                           const ColumnFabricMemory& srcMem, uint8_t srcFamCount, uint8_t srcStrataCount,
                           geometry::Vec3 srcNormal, geometry::Vec3 dstNormal);
void unpackFabricMemory(const ColumnFabricCore& accCore, const ColumnFabricMemory* accMem,
                        double invSupport, double invArea, CellFabric& out);

void shipColumn(const grid::IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                const TransportFeatures& feat);

void packAndBuildTransportSweeps(const CrustTransportContext& ctx, const grid::IcoGrid& mesh,
                                 const CrustTransportGeometry& geometry, std::span<const double> flux,
                                 double dtYears, double step, int steps, bool limitOutflow,
                                 const TransportFeatures& feat, core::Workers* workers, CrustTransportWorkspace& ws);

void gatherTransportStep(const CrustTransportContext& ctx, const grid::IcoGrid& mesh,
                         const CrustTransportGeometry& geometry,
                         const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                         const TransportFeatures& feat, bool withExchange, bool finalStep,
                         core::Workers* workers, CrustTransportWorkspace& ws);

} // namespace derivean::tectonics
