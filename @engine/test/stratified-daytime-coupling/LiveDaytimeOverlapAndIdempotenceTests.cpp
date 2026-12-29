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
#include <span>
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

[[nodiscard]] double computeTotalPatchSoluteMassKilograms(
    const LocalSurfaceFlowPatch& patch,
    const std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>& solutes) noexcept {
    world::CompensatedSum sum{};
    const std::size_t cellCount = std::min(patch.state.cells.size(), solutes.size());
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(sum, std::max(0.0, solutes[cellIndex][speciesIndex]) * cellArea);
        }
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
    double radiusMeters, double edgeBlendMarginMeters, const StratifiedContinuumMaterialCatalog& catalog) {
    constexpr std::uint32_t sideColumns = 128U;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const std::array<double, maximumReactiveSoluteSpeciesCount> perchedSolutes{0.05, 0.02, 0.0, 0.0};
    std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(sideColumns) * sideColumns);

    for (std::uint32_t northIndex = 0U; northIndex < sideColumns; ++northIndex) {
        const double localNorthMeters = -64.0 + (static_cast<double>(northIndex) + 0.5);
        for (std::uint32_t eastIndex = 0U; eastIndex < sideColumns; ++eastIndex) {
            const double localEastMeters = -64.0 + (static_cast<double>(eastIndex) + 0.5);
            const double globalEastMeters = centerOffsetEastMeters + localEastMeters;
            auto& columnSpans =
                columns[static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(sideColumns) + eastIndex];
            if (localNorthMeters >= -6.0 && localNorthMeters <= -1.0 && globalEastMeters >= -6.0 &&
                globalEastMeters <= 6.0) {
                columnSpans.push_back(makeStratifiedColumnSpan(0.0, 2.0, fineArgillaceousEndMemberSolidRowIndex, 0.03,
                                                               0.90, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10,
                                                               zeroSolutes, catalog));
                columnSpans.push_back(makeStratifiedColumnSpan(2.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex,
                                                               0.30, 0.50, 0.0, 293.15, aqueousCarrierFluidRowIndex,
                                                               0.95, perchedSolutes, catalog));
            } else {
                columnSpans.push_back(makeStratifiedColumnSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex,
                                                               0.30, 0.50, 0.0, 293.15, aqueousCarrierFluidRowIndex,
                                                               0.05, zeroSolutes, catalog));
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
    return buildExplicitStratifiedMatterVolumeTile(tileKey, tileCenterUnit, tileEast, tileNorth, radiusMeters,
                                                   edgeBlendMarginMeters, catalog, std::move(volume));
}

[[nodiscard]] LocalSurfaceFlowPatch buildOverlapRiverPatch(const SurfaceExplorer& explorer, double radiusMeters) {
    LocalSurfaceFlowPatch patch = buildSphereAnchoredWaterPatch(explorer, radiusMeters, 32U, 2.0, 2.0);
    for (std::uint32_t southIndex = 0U; southIndex < 32U; ++southIndex) {
        const double offsetSouthMeters = -32.0 + (static_cast<double>(southIndex) + 0.5) * 2.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 32U; ++eastIndex) {
            const double offsetEastMeters = -32.0 + (static_cast<double>(eastIndex) + 0.5) * 2.0;
            if (offsetSouthMeters <= -1.0 && offsetSouthMeters >= -6.0 && offsetEastMeters >= -6.0 &&
                offsetEastMeters <= 6.0) {
                patch.state.cells[static_cast<std::size_t>(southIndex) * 32U + eastIndex].mobileDepthMeters = 0.8;
            }
        }
    }
    patch.hasActiveMobileFlow = true;
    return patch;
}

struct OverlapScenarioResult {
    bool allStepsAccepted = false;
    std::size_t activeTileCount = 0U;
    double finalPatchMassKilograms = 0.0;
    double finalSoluteMassKilograms = 0.0;
    double totalSpringMassKilograms = 0.0;
    double maximumSliceRelativeError = 0.0;
    double uniformWeightedRelativeError = 0.0;
};

[[nodiscard]] OverlapScenarioResult runOverlapScenario(const SurfaceExplorer& explorer,
                                                       const StratifiedContinuumMaterialCatalog& catalog,
                                                       core::WorkQueue& workQueue,
                                                       std::span<const double> tileOffsetsEastMeters,
                                                       double edgeBlendMarginMeters, std::uint64_t runIdentity) {
    auto cache = std::make_shared<StratifiedMatterVolumeTileCache>(8U);
    for (std::size_t index = 0U; index < tileOffsetsEastMeters.size(); ++index) {
        cache->registerMutableTile(buildOverlapApronTile(
            StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, static_cast<std::uint32_t>(200U + index),
                                          200U},
            explorer, tileOffsetsEastMeters[index], testEarthRadiusMeters, edgeBlendMarginMeters, catalog));
    }
    const SurfaceRelief relief{
        .stratifiedContinuumCache = cache,
        .sourceRunIdentity = runIdentity,
        .sourceMatterRevision = 1U,
    };
    LocalSurfaceFlowPatch patch = buildOverlapRiverPatch(explorer, testEarthRadiusMeters);
    const auto tilesBefore = cache->collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-64.0, -64.0}, {64.0, 64.0});
    double initialWeightedMass = computeTotalPatchFluidMassKilograms(patch);
    const double inverseCount = tilesBefore.empty() ? 0.0 : (1.0 / static_cast<double>(tilesBefore.size()));
    for (const auto& tile : tilesBefore) {
        initialWeightedMass += inverseCount * computeTilePoreFluidMassKilograms(tile->volume);
    }

    StratifiedDaytimeSessionState session{};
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
    const auto first = advanceLiveStratifiedDaytimeSession(session, inputs);
    const auto second = advanceLiveStratifiedDaytimeSession(session, inputs);
    const auto tilesAfter = cache->collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-64.0, -64.0}, {64.0, 64.0});
    const double finalPatchMass = computeTotalPatchFluidMassKilograms(patch);
    double finalWeightedMass = finalPatchMass;
    for (const auto& tile : tilesAfter) {
        finalWeightedMass += inverseCount * computeTilePoreFluidMassKilograms(tile->volume);
    }
    const double expectedMass =
        initialWeightedMass + first.totalNetFluidBoundaryFluxKilograms + second.totalNetFluidBoundaryFluxKilograms -
        first.totalSolidifiedCarrierFluidMassKilograms - second.totalSolidifiedCarrierFluidMassKilograms;
    return {
        .allStepsAccepted = first.allTileStepsAccepted && second.allTileStepsAccepted,
        .activeTileCount = first.activeTileCount,
        .finalPatchMassKilograms = finalPatchMass,
        .finalSoluteMassKilograms =
            computeTotalPatchSoluteMassKilograms(patch, session.surfaceFlowDissolvedSolutesByTileKey[patch.tileKey]),
        .totalSpringMassKilograms =
            first.totalSpringDischargedFluidMassKilograms + second.totalSpringDischargedFluidMassKilograms,
        .maximumSliceRelativeError = std::max(first.maximumRelativeMassError, second.maximumRelativeMassError),
        .uniformWeightedRelativeError = std::abs(finalWeightedMass - expectedMass) / std::max(initialWeightedMass, 1.0),
    };
}

} // namespace

bool checkLiveDaytimeOverlapConservationTests() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    core::WorkQueue workQueue{4U};

    // Single centered tile (0 m) vs two 113 m-pitch tiles (-56 m, +57 m; 15 m shared overlap apron [-7..+8 m])
    // vs uniform 0.5/0.5 overlapping pair verifying <= 1e-12 global partition-of-unity mass conservation.
    const auto singleResult = runOverlapScenario(explorer, catalog, workQueue, std::array{0.0}, 7.0, 76U);
    const auto overlapResult = runOverlapScenario(explorer, catalog, workQueue, std::array{-56.0, 57.0}, 7.0, 77U);
    const auto uniformResult = runOverlapScenario(explorer, catalog, workQueue, std::array{0.0, 0.0}, 0.0, 78U);

    const double patchMassInvarianceError =
        std::abs(overlapResult.finalPatchMassKilograms - singleResult.finalPatchMassKilograms) /
        std::max(singleResult.finalPatchMassKilograms, 1.0);
    const double soluteInvarianceError =
        std::abs(overlapResult.finalSoluteMassKilograms - singleResult.finalSoluteMassKilograms) /
        std::max(singleResult.finalSoluteMassKilograms, 1.0e-6);
    const double springInvarianceError =
        std::abs(overlapResult.totalSpringMassKilograms - singleResult.totalSpringMassKilograms) /
        std::max(singleResult.totalSpringMassKilograms, 1.0);

    if (!singleResult.allStepsAccepted || !overlapResult.allStepsAccepted || !uniformResult.allStepsAccepted ||
        overlapResult.activeTileCount != 2U || !(singleResult.totalSpringMassKilograms > 1.0) ||
        !(overlapResult.maximumSliceRelativeError <= 1.0e-12) ||
        !(uniformResult.uniformWeightedRelativeError <= 1.0e-12) || !(patchMassInvarianceError <= 1.0e-9) ||
        !(soluteInvarianceError <= 1.0e-9) || !(springInvarianceError <= 1.0e-6)) {
        std::printf("stratifiedDaytimeCoupling FAIL: overlap invariance/conservation (singleMass=%.3f overlapMass=%.3f "
                    "massDiff=%.3e soluteDiff=%.3e springDiff=%.3e sliceErr=%.3e uniformErr=%.3e spring=%.2f/%.2f)\n",
                    singleResult.finalPatchMassKilograms, overlapResult.finalPatchMassKilograms,
                    patchMassInvarianceError, soluteInvarianceError, springInvarianceError,
                    overlapResult.maximumSliceRelativeError, uniformResult.uniformWeightedRelativeError,
                    singleResult.totalSpringMassKilograms, overlapResult.totalSpringMassKilograms);
        return false;
    }
    std::printf("  stratifiedDaytimeCoupling overlap | 1vs2PatchDiff=%.3e soluteDiff=%.3e springDiff=%.3e "
                "sliceErr=%.3e uniformErr=%.3e spring=%.2f/%.2fkg\n",
                patchMassInvarianceError, soluteInvarianceError, springInvarianceError,
                overlapResult.maximumSliceRelativeError, uniformResult.uniformWeightedRelativeError,
                singleResult.totalSpringMassKilograms, overlapResult.totalSpringMassKilograms);
    return true;
}

} // namespace derivean::engine::test
