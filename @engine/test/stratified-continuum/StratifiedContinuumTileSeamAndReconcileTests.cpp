#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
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

    // 2. Post-revision reconcileSurfaceSupport: locate a compiled multi-span cavity column in tile 0, advance
    // columns.revision += 1 (creating a fresh empty tile cache on nextRelief), and verify reconcileSurfaceSupport
    // recompiles the tile on nextRelief so the explorer stays inside the cavity instead of ejecting onto the roof.
    const auto originTile =
        relief->stratifiedContinuumCache->findResidentTileCoveringDirection(originFrame.centerDirectionUnit);
    if (!originTile || !originTile->active) {
        std::printf("stratifiedContinuum FAIL: origin equatorial outcrop tile not resident\n");
        return false;
    }
    glm::dvec3 cavityDirection = originFrame.centerDirectionUnit;
    double cavityFloorMeters = 0.0;
    double cavityRoofMeters = 0.0;
    bool foundCompiledCavity = false;
    const StratifiedMatterVolume& volume = originTile->volume;
    for (std::uint32_t northIndex = 24U; northIndex + 24U < volume.columnCountNorth && !foundCompiledCavity;
         ++northIndex) {
        for (std::uint32_t eastIndex = 24U; eastIndex + 24U < volume.columnCountEast; ++eastIndex) {
            const auto spans = getColumnSpans(volume, eastIndex, northIndex);
            for (std::size_t index = 0U; index + 1U < spans.size(); ++index) {
                const double gapMeters = spans[index + 1U].bottomElevationMeters - spans[index].topElevationMeters;
                if (gapMeters >= 2.2) {
                    const double localEast =
                        volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * volume.columnSpacingMeters;
                    const double localNorth =
                        volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * volume.columnSpacingMeters;
                    cavityDirection = glm::normalize(originTile->centerDirectionUnit +
                                                     (localEast / radiusMeters) * originTile->eastAxisUnit +
                                                     (localNorth / radiusMeters) * originTile->northAxisUnit);
                    cavityFloorMeters = spans[index].topElevationMeters;
                    cavityRoofMeters = spans.back().topElevationMeters;
                    foundCompiledCavity = true;
                    break;
                }
            }
        }
    }
    if (!foundCompiledCavity) {
        std::printf("stratifiedContinuum FAIL: compiled equatorial fractured outcrop produced no >= 2.2 m cavity\n");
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

    SurfaceExplorer explorer{};
    explorer.up = cavityDirection;
    explorer.east = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, cavityDirection));
    explorer.south = glm::normalize(glm::cross(explorer.east, explorer.up));
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));
    explorer.flying = false;
    explorer.grounded = true;
    explorer.insideSurfaceGap = true;
    explorer.altitudeMeters = cavityFloorMeters - cavityRoofMeters;
    reconcileSurfaceSupport(explorer, radiusMeters, *relief, *nextRelief);
    const double resolvedFeetMeters = cavityRoofMeters + explorer.altitudeMeters;
    if (!nextRelief->stratifiedContinuumCache->hasAnyResidentActiveTile() || !explorer.insideSurfaceGap ||
        resolvedFeetMeters > cavityFloorMeters + 0.5) {
        std::printf("stratifiedContinuum FAIL: post-revision reconcile ejected explorer (active=%d gap=%d feet=%.2f "
                    "floor=%.2f roof=%.2f)\n",
                    static_cast<int>(nextRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()),
                    static_cast<int>(explorer.insideSurfaceGap), resolvedFeetMeters, cavityFloorMeters,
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
