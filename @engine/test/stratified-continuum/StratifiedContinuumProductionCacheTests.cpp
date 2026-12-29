#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <stop_token>
#include <type_traits>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] planetRun::Snapshot buildFracturedHighlandSnapshot(core::WorkQueue& workQueue,
                                                                 const glm::dvec3& highlandCenter) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    planetRun::Configuration configuration{};
    configuration.seed = 2027U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 574U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return {};
    }
    const planetRun::Snapshot& baseSnapshot = **baseResult;
    auto columns = std::make_shared<PlanetColumns>(*baseSnapshot.columns());
    const std::uint32_t cellCount = columns->columnCount();
    const auto& grid = *columns->grid;
    initializeColumnStratigraphyState(columns->stratigraphy, cellCount, 3U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(unit, highlandCenter), -1.0, 1.0));
        const double highlandBell = std::exp(-(angle * angle) / (0.45 * 0.45));
        columns->surfaceTemperatureKelvin[cellIndex] = 288.0;
        columns->crustTemperatureKelvin[cellIndex] = 340.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = std::clamp(0.85 * highlandBell, 0.0, 1.0);
        columns->strainRatePerSecond[cellIndex] = 2.0e-15 * highlandBell;
        columns->lithosphereFabric[cellIndex] = 0.85 * highlandBell;
        columns->stratigraphy.activeUnitCount[cellIndex] = 3U;
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 0U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 3.0e7,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 5.0e7,
                                          .porosityFraction = 0.02F,
                                          .cementationFraction = 0.94F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 1U,
                                      StratigraphicHorizonUnit{
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 2.0e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 2.4e4,
                                          .porosityFraction = 0.28F,
                                          .cementationFraction = 0.28F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 4.0e4,
                                          .porosityFraction = 0.05F,
                                          .cementationFraction = 0.90F,
                                      });
    }
    refreshAllDerivedColumnAggregatesFromStratigraphy(*columns, &workQueue);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(unit, highlandCenter), -1.0, 1.0));
        columns->elevationMeters[cellIndex] = 1'600.0 * std::exp(-(angle * angle) / (0.45 * 0.45));
    }
    columns->revision += 10U;
    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;
    return snapshot;
}

bool verifyProductionStreamingAndRevisionReset() {
    core::WorkQueue workQueue{4U};
    const glm::dvec3 highlandCenter = glm::normalize(glm::dvec3{0.85, 0.35, 0.39});
    const planetRun::Snapshot snapshot = buildFracturedHighlandSnapshot(workQueue, highlandCenter);
    const auto relief = prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->stratifiedContinuumCache ||
        relief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        std::printf("stratifiedContinuum FAIL: prepareSurfaceRelief did not initialize empty live tile cache\n");
        return false;
    }

    const double radiusMeters = snapshot.columns()->parameters.referenceRadiusMeters;
    SurfaceExplorer explorer{};
    explorer.up = highlandCenter;
    explorer.east = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, highlandCenter));
    explorer.south = glm::normalize(glm::cross(explorer.east, explorer.up));
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));

    // Verify production volumetric brick streaming + Jolt collision auto-compile active tiles with zero test wiring.
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, {0.0, 0.0}, 2.0);
    const auto plannedKeys =
        planVolumetricTerrainBricks(explorer, *relief->planetaryCells, radiusMeters, stream, {0.0, 0.0}, relief.get());
    VolumetricTerrainBrickCache brickCache{64U};
    const VolumetricTerrainCacheRevision revision = buildVolumetricTerrainCacheRevision(*relief, 1U);
    const auto visibleBricks = brickCache.requestVisibleBricks(
        explorer, *relief->planetaryCells, radiusMeters, revision,
        std::span<const VolumetricTerrainBrickKey>{plannedKeys.data(), std::min<std::size_t>(plannedKeys.size(), 8U)},
        &workQueue, 8U, nullptr, relief.get());
    const auto residentTile = relief->stratifiedContinuumCache->findResidentTileCoveringDirection(highlandCenter);
    if (!residentTile || !residentTile->active || relief->stratifiedContinuumCache->mutationRevision() < 1U ||
        visibleBricks.empty()) {
        std::printf("stratifiedContinuum FAIL: production path (hasCache=%d molten=%d planned=%zu bricks=%zu rev=%llu "
                    "tile=%d active=%d)\n",
                    static_cast<int>(relief->planetaryCells->processFields.regionalLandscapeCache != nullptr),
                    static_cast<int>(relief->planetaryCells->hasAuthoritativeMoltenSurface), plannedKeys.size(),
                    visibleBricks.size(),
                    static_cast<unsigned long long>(relief->stratifiedContinuumCache->mutationRevision()),
                    static_cast<int>(residentTile != nullptr), static_cast<int>(residentTile && residentTile->active));
        return false;
    }

    // Verify VolumetricTerrainBrickCache::requestVisibleBricks also auto-compiles directly on a stale revision.
    const auto freshBrickRelief = prepareSurfaceRelief(snapshot);
    VolumetricTerrainBrickCache directBrickCache{64U};
    const VolumetricTerrainCacheRevision staleRevision = buildVolumetricTerrainCacheRevision(*freshBrickRelief, 1U);
    const auto directBricks = directBrickCache.requestVisibleBricks(
        explorer, *freshBrickRelief->planetaryCells, radiusMeters, staleRevision,
        std::span<const VolumetricTerrainBrickKey>{plannedKeys.data(), std::min<std::size_t>(plannedKeys.size(), 4U)},
        &workQueue, 4U, nullptr, freshBrickRelief.get());
    if (!freshBrickRelief->stratifiedContinuumCache->hasAnyResidentActiveTile() || directBricks.empty()) {
        std::printf("stratifiedContinuum FAIL: requestVisibleBricks did not auto-compile on stale revision\n");
        return false;
    }

    // Verify Jolt WALK collision path also auto-compiles on a fresh cache independently.
    const auto freshCollisionRelief = prepareSurfaceRelief(snapshot);
    SurfacePlayerCollision collision{};
    SurfaceExplorer walker = explorer;
    walker.flying = false;
    walker.altitudeMeters = 0.2;
    advanceSurfaceExplorer(collision, walker, SurfaceMotion{}, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                           1.0 / 30.0, freshCollisionRelief.get());
    if (!freshCollisionRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        std::printf("stratifiedContinuum FAIL: production Jolt collision path did not auto-populate stratified tile\n");
        return false;
    }

    // [P1]-2: Advancing columns.revision on the same runIdentity must reset to a fresh cache with 0 stale tiles.
    auto nextColumns = std::make_shared<derivean::simulation::planetColumns::PlanetColumns>(*snapshot.columns());
    nextColumns->revision += 1U;
    auto nextSample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
    nextSample->columns = nextColumns;
    planetRun::Snapshot nextSnapshot = snapshot;
    nextSnapshot.sample = nextSample;
    const auto nextRelief = prepareSurfaceRelief(nextSnapshot, relief);
    if (!nextRelief || !nextRelief->stratifiedContinuumCache ||
        nextRelief->stratifiedContinuumCache == relief->stratifiedContinuumCache ||
        nextRelief->stratifiedContinuumCache->residentTileCount() != 0U ||
        nextRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        std::printf("stratifiedContinuum FAIL: Deep Time revision advance preserved stale tile cache\n");
        return false;
    }
    return true;
}

bool verifyInactiveLruEvictionBumpsMutationRevision() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(16U);
    for (auto& column : columns) {
        column.push_back(makeStratifiedColumnSpan(0.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.80, 0.0,
                                                  293.15, aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog));
    }
    const SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(4U, 4U, 1.0, -2.0, -2.0, 0.0, std::move(columns), catalog);
    const auto activeTile = buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 93U, 93U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog, std::move(volume));

    StratifiedMatterVolumeTileCache singleSlotCache{1U};
    singleSlotCache.registerMutableTile(activeTile);
    const std::uint64_t revisionBeforeEviction = singleSlotCache.mutationRevision();
    const auto flatPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                            .baseElevationMeters = 10.0,
                                                                            .eastSlopeGradient = 0.0,
                                                                            .soilThicknessMeters = 1.0f,
                                                                        });
    StratifiedTileCompilationParameters inactiveParameters{};
    inactiveParameters.columnCountEast = 8U;
    inactiveParameters.columnCountNorth = 8U;
    inactiveParameters.requireActiveOutcropFeature = true;
    static_cast<void>(
        singleSlotCache.acquireOrCompileTile(*flatPlanetary, explorer.up, testEarthRadiusMeters, inactiveParameters));
    if (singleSlotCache.hasAnyResidentActiveTile() ||
        singleSlotCache.mutationRevision() != revisionBeforeEviction + 1U) {
        std::printf("stratifiedContinuum FAIL: inactive LRU eviction did not bump mutationRevision\n");
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumProductionCache() {
    return verifyProductionStreamingAndRevisionReset() && verifyInactiveLruEvictionBumpsMutationRevision();
}

} // namespace derivean::engine::test
