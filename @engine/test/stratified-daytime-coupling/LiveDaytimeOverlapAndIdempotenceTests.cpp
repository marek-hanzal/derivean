#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::test::daytimeCouplingFixture;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] double computeTotalPatchFluidMassKilograms(const LocalSurfaceFlowPatch& patch) noexcept {
    world::CompensatedSum sum{};
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        world::accumulate(sum, std::max(0.0, cell.mobileDepthMeters) *
                                   patch.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                   std::max(cell.densityKilogramsPerCubicMeter, 1.0));
    }
    return world::combined(sum);
}

[[nodiscard]] double computeTilePoreFluidMassKilograms(const StratifiedMatterVolume& volume) noexcept {
    world::CompensatedSum sum{};
    const double columnArea = volume.columnSpacingMeters * volume.columnSpacingMeters;
    for (const auto& span : volume.spans) {
        world::accumulate(sum, std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) * columnArea);
    }
    return world::combined(sum);
}

[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> buildOverlapApronTile(
    const StratifiedMatterVolumeTileKey& tileKey, const SurfaceExplorer& explorer, double centerOffsetEastMeters,
    double radiusMeters, const StratifiedContinuumMaterialCatalog& catalog) {
    constexpr std::uint32_t sideColumns = 128U;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const std::array<double, maximumReactiveSoluteSpeciesCount> perchedSolutes{0.05, 0.02, 0.0, 0.0};
    std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(sideColumns) * sideColumns);

    for (std::uint32_t northIndex = 0U; northIndex < sideColumns; ++northIndex) {
        const double localNorthMeters = -64.0 + (static_cast<double>(northIndex) + 0.5);
        for (std::uint32_t eastIndex = 0U; eastIndex < sideColumns; ++eastIndex) {
            const double localEastMeters = -64.0 + (static_cast<double>(eastIndex) + 0.5);
            const double globalEastMeters = centerOffsetEastMeters + localEastMeters;
            const std::size_t columnIndex =
                static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(sideColumns) + eastIndex;
            auto& columnSpans = columns[columnIndex];
            if (localNorthMeters >= -6.0 && localNorthMeters <= -1.0 && globalEastMeters >= -10.0 &&
                globalEastMeters <= 2.0) {
                columnSpans.push_back(makeStratifiedColumnSpan(0.0, 2.0, lowPermeabilitySealSolidRowIndex, 0.03, 0.90,
                                                               0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10,
                                                               zeroSolutes, catalog));
                columnSpans.push_back(makeStratifiedColumnSpan(2.0, 4.0, permeableGranularSolidRowIndex, 0.30, 0.50,
                                                               0.0, 293.15, aqueousCarrierFluidRowIndex, 0.95,
                                                               perchedSolutes, catalog));
            } else {
                columnSpans.push_back(makeStratifiedColumnSpan(0.0, 2.0, permeableGranularSolidRowIndex, 0.30, 0.50,
                                                               0.0, 293.15, aqueousCarrierFluidRowIndex, 0.05,
                                                               zeroSolutes, catalog));
            }
        }
    }
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(sideColumns, sideColumns, 1.0, -64.0, -64.0,
                                                                         0.0, std::move(columns), catalog);
    const glm::dvec3 tileCenterUnit =
        glm::normalize(explorer.up + (centerOffsetEastMeters / radiusMeters) * explorer.east);
    const glm::dvec3 tileEast =
        glm::normalize(explorer.east - glm::dot(explorer.east, tileCenterUnit) * tileCenterUnit);
    const glm::dvec3 tileNorth =
        glm::normalize(-explorer.south - glm::dot(-explorer.south, tileCenterUnit) * tileCenterUnit -
                       glm::dot(-explorer.south, tileEast) * tileEast);
    return buildExplicitStratifiedMatterVolumeTile(tileKey, tileCenterUnit, tileEast, tileNorth, radiusMeters, 7.0,
                                                   catalog, std::move(volume));
}

} // namespace

bool checkLiveDaytimeOverlapConservationTests() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();

    // 113 m center-to-center pitch on 128 m tiles yields a 15 m shared overlap apron across [-7.5 m .. +7.5 m].
    const StratifiedMatterVolumeTileKey westKey{explicitStratifiedTileCubeFaceIndex, 200U, 200U};
    const StratifiedMatterVolumeTileKey eastKey{explicitStratifiedTileCubeFaceIndex, 201U, 200U};
    auto tileCache = std::make_shared<StratifiedMatterVolumeTileCache>(8U);
    tileCache->registerMutableTile(buildOverlapApronTile(westKey, explorer, -56.5, testEarthRadiusMeters, catalog));
    tileCache->registerMutableTile(buildOverlapApronTile(eastKey, explorer, 56.5, testEarthRadiusMeters, catalog));

    const SurfaceRelief relief{
        .stratifiedContinuumCache = tileCache,
        .sourceRunIdentity = 77U,
        .sourceMatterRevision = 1U,
    };

    LocalSurfaceFlowPatch patch = buildSphereAnchoredWaterPatch(explorer, testEarthRadiusMeters, 32U, 2.0, 2.0);
    for (std::uint32_t southIndex = 0U; southIndex < 32U; ++southIndex) {
        const double offsetSouthMeters = -32.0 + (static_cast<double>(southIndex) + 0.5) * 2.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 32U; ++eastIndex) {
            const double offsetEastMeters = -32.0 + (static_cast<double>(eastIndex) + 0.5) * 2.0;
            const std::size_t cellIndex = static_cast<std::size_t>(southIndex) * 32U + eastIndex;
            if (offsetSouthMeters <= -1.0 && offsetSouthMeters >= -10.0 && offsetEastMeters >= -10.0 &&
                offsetEastMeters <= 10.0) {
                patch.state.cells[cellIndex].mobileDepthMeters = 0.8;
            }
        }
    }
    patch.hasActiveMobileFlow = true;

    const auto tilesBefore = tileCache->collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-64.0, -64.0}, {64.0, 64.0});
    if (tilesBefore.size() != 2U) {
        std::printf("stratifiedDaytimeCoupling FAIL: overlap test expected 2 resident tiles, got %zu\n",
                    tilesBefore.size());
        return false;
    }
    const double initialMassKilograms = computeTotalPatchFluidMassKilograms(patch) +
                                        computeTilePoreFluidMassKilograms(tilesBefore[0U]->volume) +
                                        computeTilePoreFluidMassKilograms(tilesBefore[1U]->volume);

    core::WorkQueue workQueue{4U};
    StratifiedDaytimeSessionState sessionState{};
    const LiveStratifiedDaytimeStepInputs inputs{
        .relief = &relief,
        .observerDirectionUnit = explorer.up,
        .planetRadiusMeters = testEarthRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = 9.80665,
        .stepDeltaSeconds = 2.0,
        .activeSurfaceFlowPatch = &patch,
        .ensureNearFieldTiles = false,
        .advanceSurfaceFlowHydrodynamics = true,
        .surfaceFlowSubstepCount = 2U,
        .workQueue = &workQueue,
    };

    const LiveStratifiedDaytimeStepOutcome firstOutcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
    const LiveStratifiedDaytimeStepOutcome secondOutcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
    const auto tilesAfter = tileCache->collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-64.0, -64.0}, {64.0, 64.0});
    const double finalMassKilograms = computeTotalPatchFluidMassKilograms(patch) +
                                      computeTilePoreFluidMassKilograms(tilesAfter[0U]->volume) +
                                      computeTilePoreFluidMassKilograms(tilesAfter[1U]->volume);
    const double netBoundaryFlux =
        firstOutcome.totalNetFluidBoundaryFluxKilograms + secondOutcome.totalNetFluidBoundaryFluxKilograms;
    const double solidifiedFluid =
        firstOutcome.totalSolidifiedCarrierFluidMassKilograms + secondOutcome.totalSolidifiedCarrierFluidMassKilograms;
    const double expectedFinalMassKilograms = initialMassKilograms + netBoundaryFlux - solidifiedFluid;
    const double relativeMassError =
        std::abs(finalMassKilograms - expectedFinalMassKilograms) / std::max(initialMassKilograms, 1.0);
    const double totalInfiltrated =
        firstOutcome.totalInfiltratedFluidMassKilograms + secondOutcome.totalInfiltratedFluidMassKilograms;
    const double totalSpring =
        firstOutcome.totalSpringDischargedFluidMassKilograms + secondOutcome.totalSpringDischargedFluidMassKilograms;

    if (!firstOutcome.allTileStepsAccepted || !secondOutcome.allTileStepsAccepted ||
        firstOutcome.activeTileCount != 2U || !firstOutcome.surfaceFlowModified || !(totalInfiltrated > 10.0) ||
        !(totalSpring > 1.0) || !(relativeMassError <= 1.0e-12)) {
        std::printf(
            "stratifiedDaytimeCoupling FAIL: overlap SWE conservation (accepted=%d/%d tiles=%zu infiltrated=%.2f "
            "spring=%.2f netFlux=%.3f solid=%.3f relErr=%.3e)\n",
            static_cast<int>(firstOutcome.allTileStepsAccepted), static_cast<int>(secondOutcome.allTileStepsAccepted),
            firstOutcome.activeTileCount, totalInfiltrated, totalSpring, netBoundaryFlux, solidifiedFluid,
            relativeMassError);
        return false;
    }
    std::printf("  stratifiedDaytimeCoupling overlap | tiles=2 infiltrated=%.1fkg spring=%.1fkg netFlux=%.2fkg "
                "relErr=%.3e\n",
                totalInfiltrated, totalSpring, netBoundaryFlux, relativeMassError);
    return true;
}

} // namespace derivean::engine::test
