#pragma once

#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/type/CrustAlteration.hpp"
#include "tectonics/type/MagmaticCrust.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsContext.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

inline constexpr double ShallowSlabWaterReturn = 0.96;
inline constexpr double BuriedSlabWaterReturn = 0.92;
inline constexpr int SubductionBlockSize = 2048;
// Sub-scale deep-slab decay flush thresholds preventing 1e-70 IEEE underflow ghosts
// from permanently blocking slab retraction or triggering spurious volcanic-arc labels.
inline constexpr double SlabBasaltFlushM3 = 1.0e3;
inline constexpr double SlabPullFlushKg = 1.0e9;
inline constexpr double SlabWaterFlushM3 = 1.0e2;

struct SubductionTotals {
    double sinkingFelsic{}, recycledBasalt{}, sinkingWater{};
    double remainingWater{}, returnedWater{}, retainedWater{}, reattachedWater{}, magmaticSedimentWater{};
    double remainingLid{}, surfaceArea{}, sunkMaficHost{};
    double shallowCarbon{}, arrivingCarbon{}, arcDissolvedCarbon{}, detachedCarbon{}, reattachedCarbon{};
};

struct SubductionIntakeContext {
    double dtYears{};
    double drained{};
    double carbonatePerMafic{};
    bool hasLid{};
    bool hasSlabPull{};
    bool hasSlabWater{};
    bool hasAltered{};
    bool hasCompression{};
    bool hasEdgeFlux{};
    bool hasEdgeClosing{};
    bool hasFaultSlip{};
    bool hasVel{};
    bool hasMantleTemp{};
    bool hasMantleSamples{};
    mantle::MantleSampleCache mantleCache{};
    std::span<const double> compression;
    std::span<const uint8_t> openedCells;
    std::span<const double> localizedClosing;
    std::span<const double> precomputedEdgeClosing;
};

struct DonorEdgeSelection {
    std::array<double, 6> swept{};
    std::array<bool, 6> staged{};
    std::array<SlabDynamics, 6> candidateDyn{};
    bool anyStaged{};
    double closingArea{};
    double entryScrapedShare{};
    double scrapedSedExcessKgM2{};
    double entryExcessKgM2{};
};

geometry::Vec3 subductionParallelTransport(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to);
grid::TriangleSample projectArcWedge(const grid::IcoGrid& mesh, int32_t edgeIndex, int side, double arcOffsetM);
std::shared_ptr<const ArcGeometry> buildArcGeometry(std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers);
void supplyWedge(std::span<ArcSupply> arc, const grid::TriangleSample& wedge, ArcSupply released,
                 std::vector<int32_t>* touchedCells = nullptr, std::vector<double>* stepArcWater = nullptr);
void supplySedimentMelt(std::span<MagmaticCrust> magma, const grid::TriangleSample& wedge, MagmaticStock melt);
void relaminateFelsic(std::span<double> felsic, const grid::TriangleSample& wedge, double volume);
SlabWater withdrawSlabHydration(CrustAlteration& crust, double area, double basalt, double attached, double swept);

SlabDynamics slabDynamicsForContact(const SlabForcingContext& ctx, const SlabForcingView& view,
                                    int donor, int overriding, const grid::IcoEdge& edge);
void applyMegathrustCompliance(const SlabForcingContext& ctx, const SlabForcingView& view,
                               SlabForcingResult& out, core::Workers* workers);
void applyTrenchSuction(const SlabForcingContext& ctx, const SlabForcingView& view,
                        std::span<const uint32_t> pathStart, std::span<const uint8_t> hasOutgoingSlab,
                        double refRollbackFloorSpeed, double terminalSlabSpeed,
                        SlabForcingResult& out, core::Workers* workers);

SlabDynamics slabDynamicsForEdge(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                                 const SubductionScratch& sc, int donor, int overriding, const grid::IcoEdge& edge);
double forcedSlideM(const grid::IcoEdge& edge, double compression, double donorLid, double intactElasticThicknessM,
                    double damage, double faultPlasticM, double massExcess, double attachedExcess, double wantedM,
                    double dipRad);
DonorEdgeSelection selectDonorEdges(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                                    const SubductionScratch& sc, int i, SubductionBlockOut& out);

void prepareSubductionColumns(const SubductionContext& scx, std::span<const uint8_t> openedCells,
                              std::span<const ColumnLoad> cachedColumnLoads, core::Workers* workers,
                              SubductionScratch& sc, bool& anyDisconnectedCell, double& maficHost);
void buildTrenchShadowMap(const SubductionContext& scx, std::span<const double> compression,
                          std::span<const uint8_t> openedCells, bool anyDisconnectedCell,
                          core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals);
void refreshSlabPathDynamics(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                             std::size_t initialPaths, bool isFirstSubstep, core::Workers* workers,
                             SubductionScratch& sc);

void runSubductionIntakePhase(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                              core::Workers* workers, SubductionScratch& sc);

bool collectAndBoundStagedJobs(const SubductionContext& scx, std::size_t initialPaths, std::span<double> edgeFlux,
                               SubductionScratch& sc, SubductionTotals& totals, double& initialCarbonate);
void runSubductionAdvancePhase(const SubductionContext& scx, double dtYears, core::Workers* workers, SubductionScratch& sc);
void deliverStagedSlabsAndFinalize(const SubductionContext& scx, double dtYears, double drained,
                                   bool hasCompression, bool hasSlabWater, bool finalizePaths,
                                   bool anyArcEvents, std::vector<ArcSupply>& arcSupply,
                                   core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals);

double retractingSlideM(const grid::IcoEdge& edge, double compression, double deepExcessKg,
                        const SlabPath& path, double dtYears);
bool slabThermallyBrokenOff(const SlabPath& path, double ambientK, double fedSpeedMPerYr = 0.0);
void runSubductionStalledPhase(const SubductionContext& scx, double dtYears, std::size_t initialPaths,
                               bool hasCompression, bool finalizePaths, std::span<const double> compression,
                               core::Workers* workers, SubductionScratch& sc);
void applyStalledRetractions(const SubductionContext& scx, std::size_t initialPaths, bool hasLid,
                             SubductionScratch& sc, SubductionTotals& totals);

} // namespace derivean::tectonics
