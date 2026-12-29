// Cohesive volumetric terrain live-overlay cache revision, selective seismic collision invalidation, submerged live
// edit water-state retention, coastal/water collision parity, landing/flight support, abyssal SWE exclusion, and
// straddling brick-seam watertightness regression suite (986 lines).
#pragma once

#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <vector>

namespace derivean::engine::test::volumetricParity {

[[nodiscard]] inline bool verifyVolumetricCacheRevisionAndLiveOverlayMeshing() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto plateauPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                               .baseElevationMeters = 120.0,
                                                                               .eastSlopeGradient = 0.0,
                                                                               .soilThicknessMeters = 0.25f,
                                                                           });
    SurfaceRelief baseRelief{.planetaryCells = plateauPlanetary, .baseRevision = 1U, .revision = 1U};
    const VolumetricTerrainCacheRevision baselineRevision = buildVolumetricTerrainCacheRevision(baseRelief, 1U);
    if (baselineRevision.liveBolideLedgerRevision != 0U || baselineRevision.liveSeismicLedgerRevision != 0U ||
        baselineRevision.localFlowPatchRevision != 0U) {
        std::fprintf(stderr, "[FAIL] VolumetricParity: baseline cache revision had unexpected live overlay fields\n");
        return false;
    }

    VolumetricTerrainBrickCache brickCache{64U};
    const VolumetricTerrainBrickKey nearBrickKey{0, 120, 0, 4U, 0U};
    const VolumetricTerrainBrickKey distantBrickKey{240, 120, 0, 4U, 0U};
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *plateauPlanetary, testEarthRadiusMeters,
                                                           baselineRevision, nearBrickKey, &baseRelief));
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *plateauPlanetary, testEarthRadiusMeters,
                                                           baselineRevision, distantBrickKey, &baseRelief));

    // 1a. Live bolide crater bumps revision, selectively evicts overlapping brick, and excavates 3D column.
    auto bolideLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    bolideLedger->ledgerRevision = 1U;
    const glm::dvec3 siteDirection = glm::normalize(
        surfaceDirectionToWorld(explorer, {2.0 / testEarthRadiusMeters, 1.0, 2.0 / testEarthRadiusMeters}));
    surfaceBolides::PersistentBolideCraterEdit craterEdit{};
    craterEdit.crater.centerDirectionX = static_cast<float>(siteDirection.x);
    craterEdit.crater.centerDirectionY = static_cast<float>(siteDirection.y);
    craterEdit.crater.centerDirectionZ = static_cast<float>(siteDirection.z);
    craterEdit.crater.rimRadiusMeters = 8.0f;
    craterEdit.crater.excavationDepthMeters = 3.0f;
    craterEdit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(craterEdit.crater);
    craterEdit.planetRadiusMeters = testEarthRadiusMeters;
    craterEdit.outerBoundingRadiusMeters = 18.0;
    craterEdit.minimumNormalDot = std::cos(18.0 / testEarthRadiusMeters);
    if (!bolideLedger->craters.append(craterEdit).has_value()) {
        return false;
    }

    SurfaceRelief bolideRelief{
        .planetaryCells = plateauPlanetary, .liveBolideCraters = bolideLedger, .baseRevision = 1U, .revision = 2U};
    const VolumetricTerrainCacheRevision craterRevision = buildVolumetricTerrainCacheRevision(bolideRelief, 1U);
    bool fullCacheCleared = false;
    const auto craterEvictedKeys = brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, craterRevision,
                                                                  &bolideRelief, &fullCacheCleared);
    const bool craterEvictedNearOnly =
        !fullCacheCleared && craterRevision != baselineRevision && craterRevision.liveBolideLedgerRevision == 1U &&
        brickCache.findResidentBrick(nearBrickKey) == nullptr &&
        brickCache.findResidentBrick(distantBrickKey) != nullptr && !craterEvictedKeys.empty();
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const double dryElevationMeters =
        sampleVolumetricTerrainColumn(explorer, *plateauPlanetary, testEarthRadiusMeters, {2.0, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &baseRelief, true)
            .solidBedElevationMeters;
    const double craterElevationMeters =
        sampleVolumetricTerrainColumn(explorer, *plateauPlanetary, testEarthRadiusMeters, {2.0, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &bolideRelief, true)
            .solidBedElevationMeters;
    if (!craterEvictedNearOnly || !(craterElevationMeters < dryElevationMeters - 1.0)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: bolide crater revision/eviction failed (evictedNearOnly=%d "
                     "dry=%.3f crater=%.3f)\n",
                     static_cast<int>(craterEvictedNearOnly), dryElevationMeters, craterElevationMeters);
        return false;
    }

    // 1b. Deposited bolide voxel bumps revision and raises Scale C LOD0 volumetric terrain cleanly.
    surfaceBolides::ActiveBallisticEjectaVoxel depositedBoulder{};
    depositedBoulder.chartUpUnit = explorer.up;
    depositedBoulder.chartEastUnit = explorer.east;
    depositedBoulder.chartSouthUnit = explorer.south;
    depositedBoulder.targetBaseCellX = 7;
    depositedBoulder.targetBaseCellY = 7;
    depositedBoulder.targetSpanCells = 2U;
    depositedBoulder.targetCellAddedHeightMeters = {1.5f, 1.5f, 1.5f, 1.5f};
    depositedBoulder.initialTemperatureKelvin = 320.0f;
    depositedBoulder.temperatureKelvin = 320.0f;
    depositedBoulder.ambientTemperatureKelvin = 290.0f;
    surfaceBolides::commitLandedBallisticEjectaIntoLedger(*bolideLedger, depositedBoulder, testEarthRadiusMeters);
    bolideLedger->ledgerRevision = 2U;
    const VolumetricTerrainCacheRevision depositedRevision = buildVolumetricTerrainCacheRevision(bolideRelief, 1U);
    const double depositedElevationMeters =
        sampleVolumetricTerrainColumn(explorer, *plateauPlanetary, testEarthRadiusMeters, {2.0, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &bolideRelief, true)
            .solidBedElevationMeters;
    if (depositedRevision == craterRevision || depositedRevision.liveBolideLedgerRevision != 2U ||
        !(depositedElevationMeters > craterElevationMeters + 1.0)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: deposited voxel revision/elevation failed (rev=%llu crater=%.3f "
                     "deposited=%.3f)\n",
                     static_cast<unsigned long long>(depositedRevision.liveBolideLedgerRevision), craterElevationMeters,
                     depositedElevationMeters);
        return false;
    }

    // 1c. Live seismic fissure bumps revision, selectively evicts overlapping brick, and carves 3D column.
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *plateauPlanetary, testEarthRadiusMeters,
                                                           depositedRevision, nearBrickKey, &bolideRelief));
    auto seismicLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    seismicLedger->ledgerRevision = 1U;
    seismicLedger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 285.0};
    seismicMechanics::PersistentSeismicFissureEdit fissureEdit = seismicMechanics::buildBrittleSeismicFissureEdit(
        42U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, siteDirection, explorer.east,
        testEarthRadiusMeters, 6.2, elasticProperties, dryMelt);
    fissureEdit.halfLengthMeters = 14.0;
    fissureEdit.maximumHalfWidthMeters = 1.25;
    fissureEdit.maximumDepthMeters = 2.75;
    fissureEdit.branchHalfLengthMeters = 0.0;
    if (!seismicLedger->fissures.append(fissureEdit).has_value()) {
        return false;
    }

    SurfaceRelief seismicRelief{
        .planetaryCells = plateauPlanetary, .liveSeismicEdits = seismicLedger, .baseRevision = 1U, .revision = 3U};
    const VolumetricTerrainCacheRevision seismicRevision = buildVolumetricTerrainCacheRevision(seismicRelief, 1U);
    bool seismicFullClear = false;
    static_cast<void>(brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, seismicRevision, &seismicRelief,
                                                     &seismicFullClear));
    const double seismicElevationMeters =
        sampleVolumetricTerrainColumn(explorer, *plateauPlanetary, testEarthRadiusMeters, {2.0, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &seismicRelief, true)
            .solidBedElevationMeters;
    if (seismicFullClear || seismicRevision.liveSeismicLedgerRevision != 1U ||
        brickCache.findResidentBrick(nearBrickKey) != nullptr ||
        brickCache.findResidentBrick(distantBrickKey) == nullptr ||
        !(seismicElevationMeters < dryElevationMeters - 0.5)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: seismic revision/eviction failed (fullClear=%d dry=%.3f seismic=%.3f)\n",
                     static_cast<int>(seismicFullClear), dryElevationMeters, seismicElevationMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifySurfaceCollisionPatchTracksSeismicLedgerRevision() {
    using namespace surfaceExplorer;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    auto nonVolumetricPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                               .baseElevationMeters = 100.0,
                                                                               .eastSlopeGradient = 0.0,
                                                                           });
    nonVolumetricPlanetary->processFields.valid = false; // Force 2.5D SurfaceCollisionPatch path.
    SurfaceRelief relief{.planetaryCells = nonVolumetricPlanetary, .baseRevision = 10U, .revision = 10U};

    SurfacePlayerCollision collision{};
    explorer.flying = false;
    explorer.chartMeters = {0.0, 0.0};
    const double groundMeters = readSurfaceExplorerGroundElevationMeters(explorer, testEarthRadiusMeters, &relief);
    const auto initialMove = collision.move(explorer, &relief, testEarthRadiusMeters, {0.0, groundMeters + 0.02, 0.0},
                                            {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.10);
    const std::uint64_t rebuildsBeforeSeismic = collision.terrainRebuildCount();
    if (!collision.hasActiveVolumetricTerrainCollision() || !initialMove.onGround ||
        std::abs(initialMove.feetMeters.y - groundMeters) > 0.15) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: seismic control move failed (volumetric=%d onGround=%d y=%.3f "
                     "ground=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(initialMove.onGround), initialMove.feetMeters.y, groundMeters);
        return false;
    }

    // Add seismic fissure right beneath the player WITHOUT changing relief.baseRevision.
    auto seismicLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    seismicLedger->ledgerRevision = 1U;
    seismicLedger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 285.0};
    const glm::dvec3 centerUnit = surfaceGroundDirection(explorer, testEarthRadiusMeters);
    seismicMechanics::PersistentSeismicFissureEdit fissureEdit = seismicMechanics::buildBrittleSeismicFissureEdit(
        99U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, centerUnit, explorer.east, testEarthRadiusMeters,
        6.2, elasticProperties, dryMelt);
    fissureEdit.halfLengthMeters = 16.0;
    fissureEdit.maximumHalfWidthMeters = 1.5;
    fissureEdit.maximumDepthMeters = 2.75;
    fissureEdit.branchHalfLengthMeters = 0.0;
    if (!seismicLedger->fissures.append(fissureEdit).has_value()) {
        return false;
    }

    relief.liveSeismicEdits = seismicLedger;
    relief.revision = 11U;
    glm::dvec3 dropFeet{0.0, groundMeters + 0.02, 0.0};
    double verticalSpeed = 0.0;
    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        const auto stepResult = collision.move(explorer, &relief, testEarthRadiusMeters, dropFeet, {0.0, 0.0, 0.0}, 0.0,
                                               verticalSpeed, false, 9.81, 0.05);
        dropFeet = stepResult.feetMeters;
        verticalSpeed = stepResult.verticalMetersPerSecond;
    }
    const std::uint64_t rebuildsAfterSeismic = collision.terrainRebuildCount();
    static_cast<void>(collision.move(explorer, &relief, testEarthRadiusMeters, dropFeet, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsAfterSteadyStep = collision.terrainRebuildCount();
    if (!(rebuildsAfterSeismic > rebuildsBeforeSeismic) || rebuildsAfterSteadyStep != rebuildsAfterSeismic ||
        !(dropFeet.y < groundMeters - 0.4)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: 2.5D patch did not invalidate on LiveSeismicLedger::ledgerRevision "
                     "(rebuilds=%llu->%llu->%llu dropY=%.3f)\n",
                     static_cast<unsigned long long>(rebuildsBeforeSeismic),
                     static_cast<unsigned long long>(rebuildsAfterSeismic),
                     static_cast<unsigned long long>(rebuildsAfterSteadyStep), dropFeet.y);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyVolumetricCoastalCliffAndWaterCollisionParity() {
    using namespace surfaceExplorer;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    auto coastalPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 0.0,
                                                                         .eastSlopeGradient = 1.15,
                                                                         .coarseSiliciclasticMeters = 200.0f,
                                                                         .lithificationFraction = 0.90f,
                                                                         .brittleDamage = 0.40f,
                                                                     });
    const std::size_t cellCount = coastalPlanetary->grid->totalCellCount;
    const SurfaceRelief dryReferenceRelief{.planetaryCells = coastalPlanetary, .baseRevision = 1U, .revision = 1U};
    const double shorelineSeaLevelMeters =
        sampleSurfaceReliefElevationMeters(dryReferenceRelief, explorer.up, testEarthRadiusMeters);
    coastalPlanetary->hasAuthoritativeSurfaceWater = true;
    // Uniform water basin with sea level anchored to the interpolated solid bed at east = 0.0 m puts the exact
    // shoreline at east = 0.0 m (dry 3D cliff for east > 0, submerged seabed plunging into liquid ocean for east < 0).
    coastalPlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 80.0f);
    coastalPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, shorelineSeaLevelMeters);
    refreshPlanetarySurfaceReliefBounds(*coastalPlanetary);

    auto makeWaterWaveSnapshot = [&](double waveOffsetMeters, std::uint64_t patchRevision) {
        const double waterElevationMeters = shorelineSeaLevelMeters + waveOffsetMeters;
        auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
        snapshot->fluidKind = SurfaceFlowFluidKind::Water;
        snapshot->centerDirectionUnit = explorer.up;
        snapshot->eastAxisUnit = explorer.east;
        snapshot->southAxisUnit = explorer.south;
        snapshot->planetRadiusMeters = testEarthRadiusMeters;
        snapshot->halfExtentMeters = 16.0;
        snapshot->cellSpacingMeters = 2.0;
        snapshot->edgeBlendMarginMeters = 2.0;
        snapshot->minimumNormalDot = std::cos(32.0 / testEarthRadiusMeters);
        snapshot->gridSideCells = 16U;
        snapshot->patchRevision = patchRevision;
        snapshot->hasActiveMobileFlow = true;
        snapshot->minimumElevationMeters = shorelineSeaLevelMeters - 12.0;
        snapshot->maximumElevationMeters = waterElevationMeters;
        const std::size_t gridCells = 256U;
        snapshot->surfaceElevationMeters.assign(gridCells, waterElevationMeters);
        snapshot->temperatureKelvin.assign(gridCells, 286.0f);
        snapshot->liquidMassFraction.assign(gridCells, 1.0f);
        snapshot->mobileDepthMeters.assign(gridCells, 0.0f);
        snapshot->matteAlbedoRgb.assign(gridCells, glm::vec3{0.02f, 0.05f, 0.09f});
        snapshot->initialWaterMask.assign(gridCells, 0U);
        for (std::size_t row = 0U; row < 16U; ++row) {
            for (std::size_t column = 0U; column < 16U; ++column) {
                const double localEast = -16.0 + (static_cast<double>(column) + 0.5) * 2.0;
                if (localEast < 0.0) {
                    snapshot->mobileDepthMeters[row * 16U + column] = static_cast<float>(12.0 + waveOffsetMeters);
                    snapshot->initialWaterMask[row * 16U + column] = 1U;
                }
            }
        }
        return snapshot;
    };

    SurfaceRelief coastalRelief{
        .planetaryCells = coastalPlanetary,
        .localFlow = makeWaterWaveSnapshot(0.25, 1U),
        .baseRevision = 1U,
        .revision = 1U,
    };

    SurfacePlayerCollision collision{};
    SurfaceExplorer cliffWalker = explorer;
    cliffWalker.flying = false;
    // Dry 3D coastal cliff ~2.3 m above sea level (< 3.5 m vertical proximity to water, inland of surf cells).
    cliffWalker.chartMeters = {2.0, 0.0};
    const double cliffGroundMeters =
        readSurfaceExplorerGroundElevationMeters(cliffWalker, testEarthRadiusMeters, &coastalRelief);
    const auto cliffStep =
        collision.move(cliffWalker, &coastalRelief, testEarthRadiusMeters, {2.0, cliffGroundMeters + 0.02, 0.0},
                       {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.10);
    const std::uint64_t rebuildsOnDryCliff = collision.terrainRebuildCount();
    coastalRelief.localFlow = makeWaterWaveSnapshot(0.40, 2U);
    coastalRelief.revision = 2U;
    static_cast<void>(collision.move(cliffWalker, &coastalRelief, testEarthRadiusMeters,
                                     {2.0, cliffStep.feetMeters.y, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05));
    if (!collision.hasActiveVolumetricTerrainCollision() || !cliffStep.onGround ||
        collision.terrainRebuildCount() != rebuildsOnDryCliff) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: coastal cliff dropped 3D collision or rebuilt on dry waves "
                     "(active=%d onGround=%d rebuilds=%llu->%llu cliffGround=%.3f seaLevel=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(cliffStep.onGround), static_cast<unsigned long long>(rebuildsOnDryCliff),
                     static_cast<unsigned long long>(collision.terrainRebuildCount()), cliffGroundMeters,
                     shorelineSeaLevelMeters);
        return false;
    }

    // Over open water (seabed ~4.6 m below sea level, live liquid water surface at seaLevel + 0.40 m), volumetric
    // cliffs stay active AND the companion water surface body supports the player at the liquid water surface.
    SurfaceExplorer waterWalker = explorer;
    waterWalker.flying = false;
    waterWalker.chartMeters = {-4.0, 0.0};
    const double expectedWaterSurfaceMeters = shorelineSeaLevelMeters + 0.40;
    glm::dvec3 waterFeet{-4.0, expectedWaterSurfaceMeters + 0.15, 0.0};
    double waterVerticalSpeed = 0.0;
    SurfacePlayerCollisionResult lastWaterStep{};
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        lastWaterStep = collision.move(waterWalker, &coastalRelief, testEarthRadiusMeters, waterFeet, {0.0, 0.0, 0.0},
                                       0.0, waterVerticalSpeed, false, 9.81, 0.05);
        waterFeet = lastWaterStep.feetMeters;
        waterVerticalSpeed = lastWaterStep.verticalMetersPerSecond;
    }
    if (!collision.hasActiveVolumetricTerrainCollision() || !lastWaterStep.onGround ||
        std::abs(waterFeet.y - expectedWaterSurfaceMeters) > 0.35) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: open water support mismatch (active=%d onGround=%d feetY=%.3f "
                     "expected=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(lastWaterStep.onGround), waterFeet.y, expectedWaterSurfaceMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyVolumetricLandingAndFlightSupportParity() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto snowyPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                             .baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 0.18,
                                                                             .surfaceTemperatureKelvin = 248.0f,
                                                                             .snowIceFraction = 0.96f,
                                                                             .glacierFraction = 0.85f,
                                                                         });
    const SurfaceRelief snowyRelief{.planetaryCells = snowyPlanetary, .baseRevision = 1U, .revision = 1U};

    SurfaceExplorer landedWalker = explorer;
    landedWalker.flying = false;
    landedWalker.chartMeters = {2.0, 2.0};
    settleSurfaceLanding(landedWalker, testEarthRadiusMeters, snowyRelief);
    const double landedFeetMeters =
        readSurfaceExplorerGroundElevationMeters(landedWalker, testEarthRadiusMeters, &snowyRelief) +
        landedWalker.altitudeMeters;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const auto landedColumn = surfaceExplorer::detail::sampleVolumetricColumnWithSlopeGradient(
        landedWalker, *snowyPlanetary, testEarthRadiusMeters, landedWalker.chartMeters, hint, &snowyRelief);
    const double landedSignedDistanceMeters = evaluateVolumetricTerrainSignedDistanceMeters(
        landedColumn, {landedWalker.chartMeters.x, landedFeetMeters, landedWalker.chartMeters.y});
    if (landedFeetMeters < landedColumn.solidBedElevationMeters - 0.02 || landedSignedDistanceMeters < -0.02) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: settleSurfaceLanding clipped inside 3D surface "
                     "(feet=%.3f bed=%.3f sdf=%.4f)\n",
                     landedFeetMeters, landedColumn.solidBedElevationMeters, landedSignedDistanceMeters);
        return false;
    }

    SurfacePlayerCollision collision{};
    SurfaceExplorer descendingFlyer = landedWalker;
    descendingFlyer.flying = true;
    descendingFlyer.altitudeMeters = 2.0;
    SurfaceMotion descendMotion{};
    descendMotion.vertical = -1.0;
    descendMotion.cruiseMetersPerSecond = 20.0;
    for (int frameIndex = 0; frameIndex < 30; ++frameIndex) {
        advanceSurfaceExplorer(collision, descendingFlyer, descendMotion, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 30.0, &snowyRelief);
    }
    const double flyerFeetMeters =
        readSurfaceExplorerGroundElevationMeters(descendingFlyer, testEarthRadiusMeters, &snowyRelief) +
        descendingFlyer.altitudeMeters;
    const double flyerSignedDistanceMeters = evaluateVolumetricTerrainSignedDistanceMeters(
        landedColumn, {descendingFlyer.chartMeters.x, flyerFeetMeters, descendingFlyer.chartMeters.y});
    if (!(flyerSignedDistanceMeters >= flightMinimumGroundClearanceMeters - 0.20)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: FLY mode clipped into 3D snow/glacier surface (sdf=%.4f min=%.3f)\n",
                     flyerSignedDistanceMeters, flightMinimumGroundClearanceMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyAbyssalOceanSwePatchExclusion() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto deepAbyssalPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = -2'353.59,
                                                                                .eastSlopeGradient = 0.0,
                                                                                .surfaceTemperatureKelvin = 576.0f,
                                                                                .coarseSiliciclasticMeters = 120.0f,
                                                                                .lithificationFraction = 0.85f,
                                                                            });
    const std::size_t cellCount = deepAbyssalPlanet->grid->totalCellCount;
    deepAbyssalPlanet->hasAuthoritativeSurfaceWater = true;
    deepAbyssalPlanet->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2'353.59f);
    deepAbyssalPlanet->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    refreshPlanetarySurfaceReliefBounds(*deepAbyssalPlanet);

    // 16 m local shallow-water wave patch over a 2,353.59 m abyssal ocean must retain true abyssal depth (> 72 m)
    // rather than collapsing depth to the 64 m clamped opaque seabed floor.
    auto swePatch = std::make_shared<LocalSurfaceFlowSnapshot>();
    swePatch->fluidKind = SurfaceFlowFluidKind::Water;
    swePatch->centerDirectionUnit = explorer.up;
    swePatch->eastAxisUnit = explorer.east;
    swePatch->southAxisUnit = explorer.south;
    swePatch->planetRadiusMeters = testEarthRadiusMeters;
    swePatch->halfExtentMeters = 16.0;
    swePatch->cellSpacingMeters = 2.0;
    swePatch->edgeBlendMarginMeters = 2.0;
    swePatch->minimumNormalDot = std::cos(32.0 / testEarthRadiusMeters);
    swePatch->gridSideCells = 16U;
    swePatch->patchRevision = 5U;
    swePatch->hasActiveMobileFlow = true;
    swePatch->minimumElevationMeters = -16.0;
    swePatch->maximumElevationMeters = 0.15;
    constexpr std::size_t sweCellCount = 256U;
    swePatch->surfaceElevationMeters.assign(sweCellCount, 0.15);
    swePatch->temperatureKelvin.assign(sweCellCount, 576.0f);
    swePatch->liquidMassFraction.assign(sweCellCount, 1.0f);
    swePatch->mobileDepthMeters.assign(sweCellCount, 16.0f);
    swePatch->matteAlbedoRgb.assign(sweCellCount, glm::vec3{0.02f, 0.04f, 0.08f});
    swePatch->initialWaterMask.assign(sweCellCount, 1U);

    SurfaceRelief abyssalRelief{
        .planetaryCells = deepAbyssalPlanet,
        .localFlow = swePatch,
        .sourceRunIdentity = 7U,
        .sourceMatterRevision = 11U,
        .baseRevision = 3U,
        .revision = 5U,
    };
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext abyssalColumn =
        sampleVolumetricTerrainColumn(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, {2.0, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &abyssalRelief, true);
    const VolumetricTerrainColumnContext abyssalMarginColumn =
        sampleVolumetricTerrainColumn(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, {15.5, 2.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &abyssalRelief, true);
    hint = invalidDelaunayTriangleHint;
    const VolumetricHorizontalFootprintPlan abyssalPlan = evaluateVolumetricHorizontalFootprintPlan(
        explorer, *deepAbyssalPlanet, testEarthRadiusMeters, 0, 0, 32U, hint, &abyssalRelief);

    SurfaceRelief bumpedBaseRelief = abyssalRelief;
    bumpedBaseRelief.baseRevision = 4U;
    auto bumpedPlanetary = std::make_shared<PlanetarySurfaceRelief>(*deepAbyssalPlanet);
    bumpedPlanetary->sourceMatterRevision = deepAbyssalPlanet->sourceMatterRevision + 1U;
    SurfaceRelief bumpedMatterRelief = abyssalRelief;
    bumpedMatterRelief.planetaryCells = bumpedPlanetary;
    bumpedMatterRelief.sourceMatterRevision = 12U;
    SurfaceRelief ambientDayTimeRelief = abyssalRelief;
    ambientDayTimeRelief.sourceMatterRevision = 12U;
    SurfaceRelief bumpedRunRelief = abyssalRelief;
    bumpedRunRelief.sourceRunIdentity = 8U;
    const VolumetricTerrainCacheRevision baseCacheRevision = buildVolumetricTerrainCacheRevision(abyssalRelief, 1U);
    const bool revisionsInvalidateBase =
        !baseCacheRevision.matchesBasePlanetaryRevision(buildVolumetricTerrainCacheRevision(bumpedBaseRelief, 1U)) &&
        !baseCacheRevision.matchesBasePlanetaryRevision(buildVolumetricTerrainCacheRevision(bumpedMatterRelief, 1U)) &&
        !baseCacheRevision.matchesBasePlanetaryRevision(buildVolumetricTerrainCacheRevision(bumpedRunRelief, 1U)) &&
        baseCacheRevision.matchesBasePlanetaryRevision(buildVolumetricTerrainCacheRevision(ambientDayTimeRelief, 1U));

    if (!abyssalColumn.hasWater || !(abyssalColumn.waterDepthMeters > volumetricAbyssalExclusionDepthMeters) ||
        !(abyssalColumn.waterDepthMeters > 2'300.0) || !abyssalMarginColumn.hasWater ||
        !(abyssalMarginColumn.waterDepthMeters > 2'300.0) || !abyssalPlan.valid || !abyssalPlan.allProbesAbyssalWater ||
        !revisionsInvalidateBase) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: abyssal SWE exclusion or base revision failed (hasWater=%d "
                     "depth=%.2f m marginDepth=%.2f m allAbyssal=%d baseRevOk=%d)\n",
                     static_cast<int>(abyssalColumn.hasWater), abyssalColumn.waterDepthMeters,
                     abyssalMarginColumn.waterDepthMeters, static_cast<int>(abyssalPlan.allProbesAbyssalWater),
                     static_cast<int>(revisionsInvalidateBase));
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyLiveOverlayStraddlingBrickSeamZeroGap() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto slopePlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                             .baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 0.85,
                                                                             .coarseSiliciclasticMeters = 200.0f,
                                                                             .lithificationFraction = 0.90f,
                                                                             .brittleDamage = 0.35f,
                                                                         });

    const glm::dvec3 seamDirection = glm::normalize(
        surfaceDirectionToWorld(explorer, {4.0 / testEarthRadiusMeters, 1.0, 2.0 / testEarthRadiusMeters}));
    auto bolideLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    bolideLedger->ledgerRevision = 1U;
    surfaceBolides::PersistentBolideCraterEdit seamCrater{};
    seamCrater.crater.centerDirectionX = static_cast<float>(seamDirection.x);
    seamCrater.crater.centerDirectionY = static_cast<float>(seamDirection.y);
    seamCrater.crater.centerDirectionZ = static_cast<float>(seamDirection.z);
    seamCrater.crater.rimRadiusMeters = 3.5f;
    seamCrater.crater.excavationDepthMeters = 2.2f;
    seamCrater.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(seamCrater.crater);
    seamCrater.planetRadiusMeters = testEarthRadiusMeters;
    seamCrater.outerBoundingRadiusMeters = 8.0;
    seamCrater.minimumNormalDot = std::cos(8.0 / testEarthRadiusMeters);
    if (!bolideLedger->craters.append(seamCrater).has_value()) {
        return false;
    }

    // Deposited boulder straddling x = 4.0 m (cells 15..16 = [3.75..4.25 m]) right on the brick seam.
    surfaceBolides::ActiveBallisticEjectaVoxel seamBoulder{};
    seamBoulder.chartUpUnit = explorer.up;
    seamBoulder.chartEastUnit = explorer.east;
    seamBoulder.chartSouthUnit = explorer.south;
    seamBoulder.targetBaseCellX = 15;
    seamBoulder.targetBaseCellY = 7;
    seamBoulder.targetSpanCells = 2U;
    seamBoulder.targetCellAddedHeightMeters = {1.25f, 1.25f, 1.25f, 1.25f};
    seamBoulder.initialTemperatureKelvin = 320.0f;
    seamBoulder.temperatureKelvin = 320.0f;
    seamBoulder.ambientTemperatureKelvin = 290.0f;
    surfaceBolides::commitLandedBallisticEjectaIntoLedger(*bolideLedger, seamBoulder, testEarthRadiusMeters);

    auto seismicLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    seismicLedger->ledgerRevision = 1U;
    seismicLedger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 285.0};
    seismicMechanics::PersistentSeismicFissureEdit seamFissure = seismicMechanics::buildBrittleSeismicFissureEdit(
        77U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, seamDirection, explorer.east,
        testEarthRadiusMeters, 6.0, elasticProperties, dryMelt);
    seamFissure.halfLengthMeters = 8.0;
    seamFissure.maximumHalfWidthMeters = 0.85;
    seamFissure.maximumDepthMeters = 2.0;
    seamFissure.branchHalfLengthMeters = 0.0;
    if (!seismicLedger->fissures.append(seamFissure).has_value()) {
        return false;
    }

    const SurfaceRelief straddlingRelief{
        .planetaryCells = slopePlanetary,
        .liveBolideCraters = bolideLedger,
        .liveSeismicEdits = seismicLedger,
        .baseRevision = 1U,
        .revision = 1U,
    };

    const VolumetricTerrainColumnGrid leftGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *slopePlanetary, testEarthRadiusMeters, 0, 0, 4U, &straddlingRelief);
    const VolumetricTerrainColumnGrid rightGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *slopePlanetary, testEarthRadiusMeters, 4, 0, 4U, &straddlingRelief);
    const VolumetricTerrainElevationRange leftRange = computeActiveVolumetricBrickElevationRange(leftGrid);
    const VolumetricTerrainElevationRange rightRange = computeActiveVolumetricBrickElevationRange(rightGrid);
    const std::int32_t minimumOriginY =
        std::min(leftRange.minimumBrickOriginElevationMeters, rightRange.minimumBrickOriginElevationMeters);
    const std::int32_t maximumOriginY =
        std::max(leftRange.maximumBrickOriginElevationMeters, rightRange.maximumBrickOriginElevationMeters);

    const auto appendBrickMesh = [](VolumetricTerrainBrickMesh& combinedInOut,
                                    const VolumetricTerrainBrickMesh& brickMesh) {
        const auto baseVertexIndex = static_cast<std::uint32_t>(combinedInOut.vertices.size());
        const std::size_t surfaceVertices =
            brickMesh.surfaceVertexCount > 0U ? brickMesh.surfaceVertexCount : brickMesh.vertices.size();
        const std::size_t surfaceIndices = brickMesh.surfaceTriangleIndexCount > 0U
                                               ? brickMesh.surfaceTriangleIndexCount
                                               : brickMesh.triangleIndices.size();
        combinedInOut.vertices.insert(combinedInOut.vertices.end(), brickMesh.vertices.begin(),
                                      brickMesh.vertices.begin() + static_cast<std::ptrdiff_t>(surfaceVertices));
        for (std::size_t indexOffset = 0U; indexOffset < surfaceIndices; ++indexOffset) {
            combinedInOut.triangleIndices.push_back(baseVertexIndex + brickMesh.triangleIndices[indexOffset]);
        }
    };

    VolumetricTerrainBrickMesh leftColumnMesh{};
    VolumetricTerrainBrickMesh rightColumnMesh{};
    VolumetricTerrainBrickMesh combinedSeamMesh{};
    for (std::int32_t originY = minimumOriginY; originY <= maximumOriginY; originY += 4) {
        const VolumetricTerrainBrickMesh leftBrick = buildVolumetricTerrainBrickMesh(leftGrid, {0, originY, 0, 4U, 0U});
        const VolumetricTerrainBrickMesh rightBrick =
            buildVolumetricTerrainBrickMesh(rightGrid, {4, originY, 0, 4U, 0U});
        appendBrickMesh(leftColumnMesh, leftBrick);
        appendBrickMesh(rightColumnMesh, rightBrick);
        appendBrickMesh(combinedSeamMesh, leftBrick);
        appendBrickMesh(combinedSeamMesh, rightBrick);
    }
    const std::vector<glm::dvec3> leftBoundaryVertices = collectBrickOpenBoundaryVertices(leftColumnMesh);
    const std::vector<glm::dvec3> rightBoundaryVertices = collectBrickOpenBoundaryVertices(rightColumnMesh);
    const std::vector<glm::dvec3> combinedBoundaryVertices = collectBrickOpenBoundaryVertices(combinedSeamMesh);

    double maximumSeamGapMeters = 0.0;
    std::uint32_t matchedSeamVertices = 0U;
    for (const glm::dvec3& leftPoint : leftBoundaryVertices) {
        if (std::abs(leftPoint.x - 4.0) >= 0.30 || leftPoint.z <= 0.30 || leftPoint.z >= 3.70) {
            continue;
        }
        double nearestDistanceMeters = std::numeric_limits<double>::infinity();
        for (const glm::dvec3& rightPoint : rightBoundaryVertices) {
            nearestDistanceMeters = std::min(nearestDistanceMeters, glm::length(leftPoint - rightPoint));
        }
        maximumSeamGapMeters = std::max(maximumSeamGapMeters, nearestDistanceMeters);
        ++matchedSeamVertices;
    }
    std::uint32_t interiorOpenBoundaryVertices = 0U;
    for (const glm::dvec3& boundaryPoint : combinedBoundaryVertices) {
        if (boundaryPoint.x > 0.30 && boundaryPoint.x < 7.70 && boundaryPoint.z > 0.30 && boundaryPoint.z < 3.70) {
            ++interiorOpenBoundaryVertices;
        }
    }
    if (matchedSeamVertices < 8U || maximumSeamGapMeters != 0.0 || interiorOpenBoundaryVertices != 0U) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: straddling live-overlay brick seam gap non-zero "
                     "(verts=%u gap=%.6e m interiorOpen=%u)\n",
                     matchedSeamVertices, maximumSeamGapMeters, interiorOpenBoundaryVertices);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyVolumetricCollisionSelectiveSeismicInvalidation() {
    using namespace surfaceExplorer;
    using namespace surfaceSession;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto plateauPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                               .baseElevationMeters = 120.0,
                                                                               .eastSlopeGradient = 0.0,
                                                                           });
    std::shared_ptr<const SurfaceRelief> relief = std::make_shared<SurfaceRelief>(
        SurfaceRelief{.planetaryCells = plateauPlanetary, .baseRevision = 1U, .revision = 1U});

    SurfacePlayerCollision collision{};
    explorer.flying = false;
    explorer.chartMeters = {0.0, 0.0};
    const double groundMeters = readSurfaceExplorerGroundElevationMeters(explorer, testEarthRadiusMeters, relief.get());
    const auto initialMove =
        collision.move(explorer, relief.get(), testEarthRadiusMeters, {0.0, groundMeters + 0.02, 0.0}, {0.0, 0.0, 0.0},
                       0.0, 0.0, false, 9.81, 0.10);
    const std::uint64_t rebuildsBeforeSeismic = collision.terrainRebuildCount();
    if (!collision.hasActiveVolumetricTerrainCollision() || !initialMove.onGround) {
        std::fprintf(stderr, "[FAIL] VolumetricParity: volumetric seismic selective-invalidation baseline failed\n");
        return false;
    }

    const auto makeFissure = [&](std::uint64_t eventIdentifier, glm::dvec2 chartMeters) {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
        seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
        seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 285.0};
        auto edit = seismicMechanics::buildBrittleSeismicFissureEdit(
            eventIdentifier, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, direction, explorer.east,
            testEarthRadiusMeters, 6.2, elasticProperties, dryMelt);
        edit.halfLengthMeters = 14.0;
        edit.maximumHalfWidthMeters = 1.5;
        edit.maximumDepthMeters = 2.75;
        edit.branchHalfLengthMeters = 0.0;
        return edit;
    };

    // (a) Distant earthquake 240 m east outside active collision bricks must preserve cached bricks (0 rebuilds).
    seismicMechanics::LiveSeismicSystem seismicSystem{};
    auto distantLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    distantLedger->ledgerRevision = 1U;
    distantLedger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    if (!distantLedger->fissures.append(makeFissure(301U, {240.0, 0.0})).has_value()) {
        return false;
    }
    seismicSystem.seismicLedger = distantLedger;
    seismicMechanics::LiveSeismicStepOutcome seismicOutcome{.seismicLedgerChanged = true};
    bool seismicTerrainChanged = false;
    const SurfaceSessionCouplingTarget couplingTarget{
        .relief = &relief,
        .explorer = &explorer,
    };
    applySeismicOutcomeToSurfaceAndFlow(couplingTarget, nullptr, &seismicSystem, seismicOutcome, testEarthRadiusMeters,
                                        seismicTerrainChanged);
    const auto afterDistantMove = collision.move(explorer, relief.get(), testEarthRadiusMeters, initialMove.feetMeters,
                                                 {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05);
    const std::uint64_t rebuildsAfterDistant = collision.terrainRebuildCount();
    if (!seismicTerrainChanged || !collision.hasActiveVolumetricTerrainCollision() ||
        rebuildsAfterDistant != rebuildsBeforeSeismic || !afterDistantMove.onGround) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: distant seismic edit wiped volumetric collision cache "
                     "(rebuilds=%llu->%llu onGround=%d)\n",
                     static_cast<unsigned long long>(rebuildsBeforeSeismic),
                     static_cast<unsigned long long>(rebuildsAfterDistant),
                     static_cast<int>(afterDistantMove.onGround));
        return false;
    }

    // (b) Nearby fissure intersecting the player's bricks MUST selectively update collision and drop the player.
    auto nearbyLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>(*distantLedger);
    nearbyLedger->ledgerRevision = 2U;
    if (!nearbyLedger->fissures.append(makeFissure(302U, {0.0, 0.0})).has_value()) {
        return false;
    }
    seismicSystem.seismicLedger = nearbyLedger;
    seismicTerrainChanged = false;
    applySeismicOutcomeToSurfaceAndFlow(couplingTarget, nullptr, &seismicSystem, seismicOutcome, testEarthRadiusMeters,
                                        seismicTerrainChanged);
    glm::dvec3 dropFeet{0.0, groundMeters + 0.02, 0.0};
    double verticalSpeed = 0.0;
    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        const auto stepResult = collision.move(explorer, relief.get(), testEarthRadiusMeters, dropFeet, {0.0, 0.0, 0.0},
                                               0.0, verticalSpeed, false, 9.81, 0.05);
        dropFeet = stepResult.feetMeters;
        verticalSpeed = stepResult.verticalMetersPerSecond;
    }
    const std::uint64_t rebuildsAfterNearby = collision.terrainRebuildCount();
    static_cast<void>(collision.move(explorer, relief.get(), testEarthRadiusMeters, dropFeet, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsAfterSteady = collision.terrainRebuildCount();
    if (!(rebuildsAfterNearby > rebuildsAfterDistant) || rebuildsAfterSteady != rebuildsAfterNearby ||
        !(dropFeet.y < groundMeters - 0.5)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: nearby seismic fissure failed selective volumetric collision update "
                     "(rebuilds=%llu->%llu->%llu dropY=%.3f ground=%.3f)\n",
                     static_cast<unsigned long long>(rebuildsAfterDistant),
                     static_cast<unsigned long long>(rebuildsAfterNearby),
                     static_cast<unsigned long long>(rebuildsAfterSteady), dropFeet.y, groundMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifySubmergedLiveEditsPreserveWaterAndDryEmergingRims() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto makeOceanPlanet = [&](double bedElevationMeters) {
        auto planet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                   .baseElevationMeters = bedElevationMeters,
                                                                   .eastSlopeGradient = 0.0,
                                                                   .surfaceTemperatureKelvin = 286.0f,
                                                                   .coarseSiliciclasticMeters = 120.0f,
                                                                   .lithificationFraction = 0.85f,
                                                               });
        const std::size_t cellCount = planet->grid->totalCellCount;
        planet->hasAuthoritativeSurfaceWater = true;
        planet->hydrosphere.cellWaterDepthMeters.assign(cellCount, static_cast<float>(-bedElevationMeters));
        planet->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        refreshPlanetarySurfaceReliefBounds(*planet);
        return planet;
    };

    const auto makeCraterLedger = [&](float rimRadiusMeters, float excavationDepthMeters, float rimHeightMeters) {
        auto ledger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
        ledger->ledgerRevision = 1U;
        surfaceBolides::PersistentBolideCraterEdit edit{};
        edit.crater.centerDirectionX = static_cast<float>(explorer.up.x);
        edit.crater.centerDirectionY = static_cast<float>(explorer.up.y);
        edit.crater.centerDirectionZ = static_cast<float>(explorer.up.z);
        edit.crater.rimRadiusMeters = rimRadiusMeters;
        edit.crater.excavationDepthMeters = excavationDepthMeters;
        edit.crater.rimHeightMeters = rimHeightMeters;
        edit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(edit.crater);
        edit.planetRadiusMeters = testEarthRadiusMeters;
        edit.outerBoundingRadiusMeters = static_cast<double>(rimRadiusMeters) * 2.5;
        edit.minimumNormalDot = std::cos(edit.outerBoundingRadiusMeters / testEarthRadiusMeters);
        if (!ledger->craters.append(edit).has_value()) {
            return std::shared_ptr<surfaceBolides::LiveBolideCraterLedger>{};
        }
        return ledger;
    };

    // 1. Shallow 4 m seabed: underwater live crater and underwater live fissure preserve hasWater == true and deepen
    //    waterDepthMeters accurately.
    const auto shallowOceanPlanet = makeOceanPlanet(-4.0);
    const auto shallowCraterLedger = makeCraterLedger(8.0f, 3.0f, 0.8f);
    if (!shallowCraterLedger) {
        return false;
    }
    const SurfaceRelief shallowBaseRelief{.planetaryCells = shallowOceanPlanet, .baseRevision = 1U, .revision = 1U};
    const SurfaceRelief shallowCraterRelief{
        .planetaryCells = shallowOceanPlanet,
        .liveBolideCraters = shallowCraterLedger,
        .baseRevision = 1U,
        .revision = 2U,
    };
    auto submergedFissureLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    submergedFissureLedger->ledgerRevision = 1U;
    submergedFissureLedger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 286.0};
    auto submergedFissure = seismicMechanics::buildBrittleSeismicFissureEdit(
        404U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, explorer.up, explorer.east, testEarthRadiusMeters,
        6.2, elasticProperties, dryMelt);
    submergedFissure.halfLengthMeters = 14.0;
    submergedFissure.maximumHalfWidthMeters = 1.5;
    submergedFissure.maximumDepthMeters = 2.75;
    submergedFissure.branchHalfLengthMeters = 0.0;
    if (!submergedFissureLedger->fissures.append(submergedFissure).has_value()) {
        return false;
    }
    const SurfaceRelief shallowFissureRelief{
        .planetaryCells = shallowOceanPlanet,
        .liveSeismicEdits = submergedFissureLedger,
        .baseRevision = 1U,
        .revision = 3U,
    };

    std::uint32_t hint = invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext baselineColumn =
        sampleVolumetricTerrainColumn(explorer, *shallowOceanPlanet, testEarthRadiusMeters, {0.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shallowBaseRelief, true);
    const VolumetricTerrainColumnContext craterCenterColumn =
        sampleVolumetricTerrainColumn(explorer, *shallowOceanPlanet, testEarthRadiusMeters, {0.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shallowCraterRelief, true);
    const VolumetricTerrainColumnContext fissureCenterColumn =
        sampleVolumetricTerrainColumn(explorer, *shallowOceanPlanet, testEarthRadiusMeters, {0.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shallowFissureRelief, true);

    const bool submergedCraterValid =
        craterCenterColumn.overriddenByLiveSurfaceEdit && craterCenterColumn.hasWater &&
        std::abs(craterCenterColumn.waterSurfaceElevationMeters - baselineColumn.waterSurfaceElevationMeters) <
            1.0e-6 &&
        craterCenterColumn.solidBedElevationMeters < baselineColumn.solidBedElevationMeters - 1.5 &&
        std::abs(craterCenterColumn.waterDepthMeters - (craterCenterColumn.waterSurfaceElevationMeters -
                                                        craterCenterColumn.solidBedElevationMeters)) < 1.0e-6 &&
        craterCenterColumn.waterDepthMeters > baselineColumn.waterDepthMeters + 1.5 &&
        craterCenterColumn.seabedWetnessFraction > 0.9f;
    const bool submergedFissureValid =
        fissureCenterColumn.overriddenByLiveSurfaceEdit && fissureCenterColumn.hasWater &&
        std::abs(fissureCenterColumn.waterSurfaceElevationMeters - baselineColumn.waterSurfaceElevationMeters) <
            1.0e-6 &&
        fissureCenterColumn.solidBedElevationMeters < baselineColumn.solidBedElevationMeters - 1.0 &&
        std::abs(fissureCenterColumn.waterDepthMeters - (fissureCenterColumn.waterSurfaceElevationMeters -
                                                         fissureCenterColumn.solidBedElevationMeters)) < 1.0e-6 &&
        fissureCenterColumn.waterDepthMeters > baselineColumn.waterDepthMeters + 1.0 &&
        fissureCenterColumn.seabedWetnessFraction > 0.9f;

    // 2. Very shallow 0.6 m seabed with a raised crater rim emerging above sea level transitions cleanly to dry
    //    (hasWater == false) on the rim while keeping the excavated bowl submerged (hasWater == true).
    const auto shoalPlanet = makeOceanPlanet(-0.6);
    const auto shoalCraterLedger = makeCraterLedger(8.0f, 3.0f, 2.4f);
    if (!shoalCraterLedger) {
        return false;
    }
    const SurfaceRelief shoalCraterRelief{
        .planetaryCells = shoalPlanet,
        .liveBolideCraters = shoalCraterLedger,
        .baseRevision = 1U,
        .revision = 4U,
    };
    const VolumetricTerrainColumnContext shoalBowlColumn =
        sampleVolumetricTerrainColumn(explorer, *shoalPlanet, testEarthRadiusMeters, {0.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shoalCraterRelief, true);
    const VolumetricTerrainColumnContext shoalRimColumn =
        sampleVolumetricTerrainColumn(explorer, *shoalPlanet, testEarthRadiusMeters, {8.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shoalCraterRelief, true);
    const bool emergingRimValid =
        shoalBowlColumn.hasWater && shoalBowlColumn.solidBedElevationMeters < -2.0 &&
        shoalBowlColumn.waterDepthMeters > 2.0 && shoalRimColumn.overriddenByLiveSurfaceEdit &&
        shoalRimColumn.solidBedElevationMeters > 0.5 && !shoalRimColumn.hasWater &&
        shoalRimColumn.waterDepthMeters == 0.0 && shoalRimColumn.seabedWetnessFraction == 0.0f;

    // 3. Shallow seabed crater deepening past the abyssal threshold stays consistent with abyssal scatter shading.
    const auto shelfEdgePlanet = makeOceanPlanet(-58.0);
    const auto shelfCraterLedger = makeCraterLedger(40.0f, 18.0f, 2.0f);
    if (!shelfCraterLedger) {
        return false;
    }
    const SurfaceRelief shelfCraterRelief{
        .planetaryCells = shelfEdgePlanet,
        .liveBolideCraters = shelfCraterLedger,
        .baseRevision = 1U,
        .revision = 5U,
    };
    const VolumetricTerrainColumnContext deepenedShelfColumn =
        sampleVolumetricTerrainColumn(explorer, *shelfEdgePlanet, testEarthRadiusMeters, {0.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &shelfCraterRelief, true);
    const bool abyssalDeepeningValid =
        deepenedShelfColumn.hasWater && deepenedShelfColumn.waterDepthMeters >= volumetricAbyssalExclusionDepthMeters &&
        glm::length(deepenedShelfColumn.matteAlbedoRgb - volumetricDeepOceanAbyssalScatterRgb) < 1.0e-4f;

    // 4. Column-grid parity (used by 3D rendered volumetric bricks): submerged 4 m crater must not double-darken and
    //    -0.6 m emerging crater rim must retain dry albedo matching sampleVolumetricTerrainColumn.
    const VolumetricTerrainColumnGrid submergedCraterGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *shallowOceanPlanet, testEarthRadiusMeters, 0, 0, 4U, &shallowCraterRelief);
    const VolumetricTerrainColumnGrid shoalRimGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *shoalPlanet, testEarthRadiusMeters, 8, 0, 4U, &shoalCraterRelief);
    const std::size_t brickOriginCornerSlot =
        static_cast<std::size_t>(volumetricBrickApronCells) * submergedCraterGrid.cornerCountPerSide +
        volumetricBrickApronCells;
    const double originCornerOffsetMeters =
        static_cast<double>(volumetricBrickApronCells) * submergedCraterGrid.voxelSpacingMeters -
        computeVolumetricHorizontalCornerOriginOffsetMeters(submergedCraterGrid.voxelSpacingMeters);
    const VolumetricTerrainColumnContext craterOriginCornerColumn = sampleVolumetricTerrainColumn(
        explorer, *shallowOceanPlanet, testEarthRadiusMeters, {originCornerOffsetMeters, originCornerOffsetMeters},
        hint, 0.25, 1.0, nullptr, nullptr, &shallowCraterRelief, true);
    const VolumetricTerrainColumnContext shoalRimOriginCornerColumn = sampleVolumetricTerrainColumn(
        explorer, *shoalPlanet, testEarthRadiusMeters, {8.0 + originCornerOffsetMeters, originCornerOffsetMeters}, hint,
        0.25, 1.0, nullptr, nullptr, &shoalCraterRelief, true);
    const VolumetricTerrainColumnContext& gridCraterCenter = submergedCraterGrid.cornerColumns[brickOriginCornerSlot];
    const VolumetricTerrainColumnContext& gridShoalRim = shoalRimGrid.cornerColumns[brickOriginCornerSlot];
    const float submergedGridAlbedoError =
        glm::length(gridCraterCenter.matteAlbedoRgb - craterOriginCornerColumn.matteAlbedoRgb);
    const float emergingRimGridAlbedoError =
        glm::length(gridShoalRim.matteAlbedoRgb - shoalRimOriginCornerColumn.matteAlbedoRgb);
    const glm::vec3 wetCounterfactualRimAlbedo = evaluateLeknerDorfWetRockAlbedoRgb(gridShoalRim.dryBedAlbedoRgb, 1.0);
    const bool gridAlbedoParityValid =
        submergedCraterGrid.valid && shoalRimGrid.valid && gridCraterCenter.hasWater &&
        std::abs(gridCraterCenter.waterDepthMeters - craterOriginCornerColumn.waterDepthMeters) < 1.0e-3 &&
        submergedGridAlbedoError < 1.0e-3f && !gridShoalRim.hasWater && gridShoalRim.waterDepthMeters == 0.0 &&
        gridShoalRim.seabedWetnessFraction == 0.0f && emergingRimGridAlbedoError < 1.0e-3f &&
        glm::length(gridShoalRim.matteAlbedoRgb - wetCounterfactualRimAlbedo) > 0.02f;

    if (!submergedCraterValid || !submergedFissureValid || !emergingRimValid || !abyssalDeepeningValid ||
        !gridAlbedoParityValid) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricParity: submerged live-edit water preservation failed (crater=%d depth=%.2f "
                     "fissure=%d depth=%.2f rimDry=%d rimBed=%.2f abyssal=%d deepDepth=%.2f gridParity=%d "
                     "submergedErr=%.4f rimErr=%.4f)\n",
                     static_cast<int>(submergedCraterValid), craterCenterColumn.waterDepthMeters,
                     static_cast<int>(submergedFissureValid), fissureCenterColumn.waterDepthMeters,
                     static_cast<int>(emergingRimValid), shoalRimColumn.solidBedElevationMeters,
                     static_cast<int>(abyssalDeepeningValid), deepenedShelfColumn.waterDepthMeters,
                     static_cast<int>(gridAlbedoParityValid), submergedGridAlbedoError, emergingRimGridAlbedoError);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkVolumetricLiveOverlayAndParityContracts() {
    bool allPassed = verifyVolumetricCacheRevisionAndLiveOverlayMeshing();
    allPassed = verifySurfaceCollisionPatchTracksSeismicLedgerRevision() && allPassed;
    allPassed = verifyVolumetricCollisionSelectiveSeismicInvalidation() && allPassed;
    allPassed = verifySubmergedLiveEditsPreserveWaterAndDryEmergingRims() && allPassed;
    allPassed = verifyVolumetricCoastalCliffAndWaterCollisionParity() && allPassed;
    allPassed = verifyVolumetricLandingAndFlightSupportParity() && allPassed;
    allPassed = verifyAbyssalOceanSwePatchExclusion() && allPassed;
    allPassed = verifyLiveOverlayStraddlingBrickSeamZeroGap() && allPassed;
    if (allPassed) {
        std::printf("[volumetric-parity] PASS cacheRevision=ok depositedVoxel=ok seismic2dPatch=ok "
                    "seismic3dSelective=ok submergedLiveWater=ok coastalCliffAndWater=ok snowLandingAndFly=ok "
                    "abyssalSwe=ok straddlingSeam=0.0m\n");
    }
    return allPassed;
}

} // namespace derivean::engine::test::volumetricParity
