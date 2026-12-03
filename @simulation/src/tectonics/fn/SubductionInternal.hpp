#pragma once

#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustAlteration.hpp"
#include "tectonics/type/MagmaticCrust.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

inline constexpr double ShallowSlabWaterReturn = 0.96;
inline constexpr double BuriedSlabWaterReturn = 0.92;
inline constexpr int SubductionBlockSize = 2048;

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

SlabDynamics slabDynamicsForContact(const planet::Planet& planet, const rheology::SlabForcingView& view,
                                    int donor, int overriding, const grid::IcoEdge& edge);
void applyMegathrustCompliance(planet::Planet& planet, const rheology::SlabForcingView& view,
                               rheology::SlabForcingResult& out, core::Workers* workers);

SlabDynamics slabDynamicsForEdge(const planet::Planet& planet, const SubductionIntakeContext& ctx,
                                 const SubductionScratch& sc, int donor, int overriding, const grid::IcoEdge& edge);
double forcedSlideM(const grid::IcoEdge& edge, double compression, double donorLid, double intactElasticThicknessM,
                    double damage, double faultPlasticM, double massExcess, double attachedExcess, double wantedM,
                    double dipRad);
DonorEdgeSelection selectDonorEdges(const planet::Planet& planet, const SubductionIntakeContext& ctx,
                                    const SubductionScratch& sc, int i, SubductionBlockOut& out);

void prepareSubductionColumns(const planet::Planet& planet, std::span<const uint8_t> openedCells,
                              std::span<const ColumnLoad> cachedColumnLoads, core::Workers* workers,
                              SubductionScratch& sc, bool& anyDisconnectedCell, double& maficHost);
void buildTrenchShadowMap(planet::Planet& planet, std::span<const double> compression,
                          std::span<const uint8_t> openedCells, bool anyDisconnectedCell,
                          core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals);
void refreshSlabPathDynamics(planet::Planet& planet, const SubductionIntakeContext& ctx,
                             std::size_t initialPaths, bool isFirstSubstep, core::Workers* workers,
                             SubductionScratch& sc);

void runSubductionIntakePhase(planet::Planet& planet, const SubductionIntakeContext& ctx,
                              core::Workers* workers, SubductionScratch& sc);

bool collectAndBoundStagedJobs(planet::Planet& planet, std::size_t initialPaths, std::span<double> edgeFlux,
                               SubductionScratch& sc, SubductionTotals& totals, double& initialCarbonate);
void runSubductionAdvancePhase(planet::Planet& planet, double dtYears, core::Workers* workers, SubductionScratch& sc);
void deliverStagedSlabsAndFinalize(planet::Planet& planet, double dtYears, double drained,
                                   bool hasCompression, bool hasSlabWater, bool finalizePaths,
                                   bool anyArcEvents, std::vector<ArcSupply>& arcSupply,
                                   core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals);

double retractingSlideM(const grid::IcoEdge& edge, double compression, double deepExcessKg,
                        const SlabPath& path, double dtYears);
void runSubductionStalledPhase(planet::Planet& planet, double dtYears, std::size_t initialPaths,
                               bool hasCompression, bool finalizePaths, std::span<const double> compression,
                               core::Workers* workers, SubductionScratch& sc);
void applyStalledRetractions(planet::Planet& planet, std::size_t initialPaths, bool hasLid,
                             SubductionScratch& sc, SubductionTotals& totals);

} // namespace derivean::tectonics
