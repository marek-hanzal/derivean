#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <stop_token>
#include <type_traits>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;

[[nodiscard]] planetRun::Snapshot buildEquatorialFracturedOutcropSnapshot(core::WorkQueue& workQueue) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    planetRun::Configuration configuration{};
    configuration.seed = 2029U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 5740U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return {};
    }
    const planetRun::Snapshot& baseSnapshot = **baseResult;
    auto columns = std::make_shared<PlanetColumns>(*baseSnapshot.columns());
    const std::uint32_t cellCount = columns->columnCount();
    const auto& grid = *columns->grid;
    const glm::dvec3 equatorialAnchor{1.0, 0.0, 0.0};
    initializeColumnStratigraphyState(columns->stratigraphy, cellCount, 3U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(unit, equatorialAnchor), -1.0, 1.0));
        const double outcropBell = std::exp(-(angle * angle) / (0.45 * 0.45));
        columns->surfaceTemperatureKelvin[cellIndex] = 288.0;
        columns->crustTemperatureKelvin[cellIndex] = 340.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = std::clamp(0.95 * outcropBell, 0.0, 1.0);
        columns->strainRatePerSecond[cellIndex] = 2.0e-15 * outcropBell;
        columns->lithosphereFabric[cellIndex] = 0.90 * outcropBell;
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
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 3.5e4,
                                          .porosityFraction = 0.30F,
                                          .cementationFraction = 0.20F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 4.5e4,
                                          .porosityFraction = 0.04F,
                                          .cementationFraction = 0.92F,
                                      });
    }
    refreshAllDerivedColumnAggregatesFromStratigraphy(*columns, &workQueue);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(unit, equatorialAnchor), -1.0, 1.0));
        columns->elevationMeters[cellIndex] = 1'600.0 * std::exp(-(angle * angle) / (0.45 * 0.45));
    }
    columns->revision += 10U;
    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;
    return snapshot;
}

bool verifySeamlessEquatorialTileOverlapAndPostRevisionCavityReconcile() {
    core::WorkQueue workQueue{4U};
    const planetRun::Snapshot snapshot = buildEquatorialFracturedOutcropSnapshot(workQueue);
    const auto relief = prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->stratifiedContinuumCache) {
        std::printf("stratifiedContinuum FAIL: equatorial outcrop relief initialization failed\n");
        return false;
    }

    const double radiusMeters = snapshot.columns()->parameters.referenceRadiusMeters;
    const StratifiedTileCompilationParameters defaultParameters{};
    const double tileEdgeMeters =
        static_cast<double>(std::max(defaultParameters.columnCountEast, defaultParameters.columnCountNorth)) *
        defaultParameters.columnSpacingMeters;
    const double tilePitchMeters =
        computeStratifiedTileNominalPitchMeters(tileEdgeMeters, defaultParameters.edgeBlendMarginMeters);
    const std::uint32_t tilesPerFace = computeStratifiedTilesPerCubeFace(radiusMeters, tilePitchMeters);
    const StratifiedMatterVolumeTileKey originKey =
        locateStratifiedContinuumTileKey({1.0, 0.0, 0.0}, radiusMeters, tilePitchMeters);
    const StratifiedTileTangentFrame originFrame = buildStratifiedTileTangentFrame(originKey, tilesPerFace);

    // 1. Walk from +40 m to +80 m across the equatorial boundary between adjacent tiles: verify prefetch happens
    // before +58 m and partition-of-unity macroBlend stays >= 0.9999 (zero 12 m macro-SDF seam trough).
    bool prefetchedAdjacentBeforeMargin = false;
    bool observedMultiTileOverlap = false;
    double minimumMacroBlend = 1.0;
    for (int offsetMeters = 40; offsetMeters <= 80; offsetMeters += 2) {
        const glm::dvec3 probeDirection =
            glm::normalize(originFrame.centerDirectionUnit +
                           (static_cast<double>(offsetMeters) / radiusMeters) * originFrame.eastAxisUnit);
        static_cast<void>(
            ensureNearFieldStratifiedMatterVolumeTiles(relief.get(), probeDirection, radiusMeters, &workQueue));
        const StratifiedTileOverlapSet overlap =
            relief->stratifiedContinuumCache->collectResidentTilesCoveringDirection(probeDirection);
        if (offsetMeters <= 56 && relief->stratifiedContinuumCache->residentTileCount() >= 2U) {
            prefetchedAdjacentBeforeMargin = true;
        }
        if (overlap.tileCount >= 2U) {
            observedMultiTileOverlap = true;
        }
        detail::StratifiedTilePointerArray pointers{};
        for (std::uint8_t index = 0U; index < overlap.tileCount; ++index) {
            pointers[index] = overlap.tiles[index].get();
        }
        double macroBlend = 0.0;
        static_cast<void>(detail::blendSignedDistanceWithStratifiedTiles(pointers, overlap.tileCount, probeDirection,
                                                                         1'600.0, 0.0, &macroBlend));
        minimumMacroBlend = std::min(minimumMacroBlend, macroBlend);
    }
    if (!(prefetchedAdjacentBeforeMargin && observedMultiTileOverlap && minimumMacroBlend >= 0.9999)) {
        std::printf("stratifiedContinuum FAIL: equatorial tile overlap seam (prefetch=%d multi=%d minBlend=%.4f)\n",
                    static_cast<int>(prefetchedAdjacentBeforeMargin), static_cast<int>(observedMultiTileOverlap),
                    minimumMacroBlend);
        return false;
    }

    // 2. Authoritative t = 0 compilation produces zero fabricated air gaps (P1-1); advancing DeepTime
    // columns.revision += 1 creates a fresh empty tile cache that reconcileSurfaceSupport repopulates, while
    // a DayTime revision preserves a real mutated cavity and keeps the explorer inside the cavity without ejection.
    const auto originTile =
        relief->stratifiedContinuumCache->findResidentTileCoveringDirection(originFrame.centerDirectionUnit);
    if (!originTile || !originTile->active || originTile->hasMultiSpanAirGaps) {
        std::printf("stratifiedContinuum FAIL: origin tile missing or fabricated t=0 cavity (gaps=%d)\n",
                    static_cast<int>(originTile && originTile->hasMultiSpanAirGaps));
        return false;
    }

    auto nextColumns = std::make_shared<derivean::simulation::planetColumns::PlanetColumns>(*snapshot.columns());
    nextColumns->revision += 1U;
    auto nextSample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
    nextSample->columns = nextColumns;
    planetRun::Snapshot nextSnapshot = snapshot;
    nextSnapshot.sample = nextSample;
    const auto nextRelief = prepareSurfaceRelief(nextSnapshot, relief);
    if (!nextRelief || !nextRelief->stratifiedContinuumCache ||
        nextRelief->stratifiedContinuumCache->residentTileCount() != 0U) {
        std::printf("stratifiedContinuum FAIL: nextRelief did not start with a fresh empty cache\n");
        return false;
    }

    SurfaceExplorer deepExplorer{};
    deepExplorer.up = originFrame.centerDirectionUnit;
    deepExplorer.east = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, deepExplorer.up));
    deepExplorer.south = glm::normalize(glm::cross(deepExplorer.east, deepExplorer.up));
    static_cast<void>(alignTerrainChart(deepExplorer, radiusMeters));
    deepExplorer.flying = false;
    deepExplorer.grounded = true;
    reconcileSurfaceSupport(deepExplorer, radiusMeters, *relief, *nextRelief);
    if (nextRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        std::printf(
            "stratifiedContinuum FAIL: P0.5 post-revision reconcile woke legacy regional tile on VolumeStack\n");
        return false;
    }

    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const double cavityFloorMeters = 1'592.0;
    const double cavityCeilingMeters = 1'597.0;
    const double cavityRoofMeters = 1'600.0;
    const bool mutatedCavity = relief->stratifiedContinuumCache->mutateResidentTile(
        originTile->key, [&](StratifiedMatterVolumeTile& mutableTile) {
            std::vector<std::vector<StratifiedColumnSpan>> columns(
                static_cast<std::size_t>(mutableTile.volume.columnCountEast) * mutableTile.volume.columnCountNorth);
            for (auto& column : columns) {
                column.push_back(makeStratifiedColumnSpan(
                    1'580.0, cavityFloorMeters, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.80, 0.0, 293.15,
                    aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog));
                column.push_back(makeStratifiedColumnSpan(cavityCeilingMeters, cavityRoofMeters,
                                                          ironOxideEndMemberSolidRowIndex, 0.10, 0.95, 0.0, 293.15,
                                                          aqueousCarrierFluidRowIndex, 0.02, zeroSolutes, catalog));
            }
            mutableTile.volume = buildStratifiedVolumeFromColumnSpans(
                mutableTile.volume.columnCountEast, mutableTile.volume.columnCountNorth,
                mutableTile.volume.columnSpacingMeters, mutableTile.volume.originEastMeters,
                mutableTile.volume.originNorthMeters, 1'580.0, std::move(columns), catalog);
        });
    auto daytimeSample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
    daytimeSample->columns = nextColumns;
    daytimeSample->time.mode = derivean::simulation::time::TimeMode::DayTime;
    daytimeSample->time.elapsedSeconds.wholeSeconds += 10;
    planetRun::Snapshot daytimeSnapshot = snapshot;
    daytimeSnapshot.sample = daytimeSample;
    const auto daytimeRelief = prepareSurfaceRelief(daytimeSnapshot, relief);

    SurfaceExplorer cavityExplorer = deepExplorer;
    cavityExplorer.insideSurfaceGap = true;
    cavityExplorer.altitudeMeters = cavityFloorMeters - cavityRoofMeters;
    reconcileSurfaceSupport(cavityExplorer, radiusMeters, *relief, *daytimeRelief);
    const double resolvedFeetMeters = cavityRoofMeters + cavityExplorer.altitudeMeters;
    if (!mutatedCavity || !daytimeRelief || !daytimeRelief->stratifiedContinuumCache->hasAnyResidentActiveTile() ||
        !cavityExplorer.insideSurfaceGap || resolvedFeetMeters > cavityFloorMeters + 0.5) {
        std::printf("stratifiedContinuum FAIL: DayTime cavity reconcile ejected explorer (gap=%d feet=%.2f "
                    "floor=%.2f roof=%.2f)\n",
                    static_cast<int>(cavityExplorer.insideSurfaceGap), resolvedFeetMeters, cavityFloorMeters,
                    cavityRoofMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumTileSeamAndReconcile() {
    return verifySeamlessEquatorialTileOverlapAndPostRevisionCavityReconcile();
}

} // namespace derivean::engine::test
