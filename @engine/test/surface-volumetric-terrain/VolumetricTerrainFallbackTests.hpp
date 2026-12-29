#pragma once

#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/fn/RefreshVolumetricTerrainCollisionBody.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>

namespace derivean::engine::test::volumetricCollision {

[[nodiscard]] inline bool verifyVolumetricCachingAndFallbackParity(surfaceExplorer::SurfacePlayerCollision& collision,
                                                                   const surfaceExplorer::SurfaceExplorer& baseExplorer,
                                                                   double& boundaryCrossMillisecondsOut) {
    using namespace surfaceExplorer;
    using namespace volumetricFixtures;

    const auto gentlePlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                                  .baseElevationMeters = 120.0,
                                                                                  .eastSlopeGradient = 0.15,
                                                                                  .soilThicknessMeters = 0.8f,
                                                                              });
    SurfaceRelief volumetricRelief{.planetaryCells = gentlePlanetary, .baseRevision = 1U, .revision = 1U};
    SurfaceExplorer probeExplorer = baseExplorer;
    probeExplorer.flying = false;
    probeExplorer.chartMeters = {0.0, 0.0};
    const double groundMeters =
        readSurfaceExplorerGroundElevationMeters(probeExplorer, testEarthRadiusMeters, &volumetricRelief);
    const glm::dvec3 probeFeet{probeExplorer.chartMeters.x, groundMeters + 0.05, probeExplorer.chartMeters.y};

    const auto volumetricMove = collision.move(probeExplorer, &volumetricRelief, testEarthRadiusMeters, probeFeet,
                                               {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.10);
    if (!collision.hasActiveVolumetricTerrainCollision() || !std::isfinite(volumetricMove.feetMeters.y)) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: failed to activate volumetric collision\n");
        return false;
    }

    // Intra-brick steps trigger 0 rebuilds; crossing a 4 m brick boundary triggers 1 cached incremental rebuild.
    const std::uint64_t rebuildsBeforeIntraBrick = collision.terrainRebuildCount();
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        const glm::dvec3 intraBrickFeet{0.5 + 0.2 * static_cast<double>(stepIndex), groundMeters + 0.20, 0.5};
        static_cast<void>(collision.move(probeExplorer, &volumetricRelief, testEarthRadiusMeters, intraBrickFeet,
                                         {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.016));
    }
    const std::uint64_t rebuildsAfterIntraBrick = collision.terrainRebuildCount();
    const auto boundaryStart = std::chrono::steady_clock::now();
    static_cast<void>(collision.move(probeExplorer, &volumetricRelief, testEarthRadiusMeters,
                                     {4.5, groundMeters + 0.90, 0.5}, {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.016));
    boundaryCrossMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - boundaryStart).count();
    const std::uint64_t rebuildsAfterBoundaryCross = collision.terrainRebuildCount();
    if (rebuildsAfterIntraBrick != rebuildsBeforeIntraBrick ||
        rebuildsAfterBoundaryCross != rebuildsAfterIntraBrick + 1U) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: brick boundary caching rebuild count invalid (%llu->%llu->%llu)\n",
                     static_cast<unsigned long long>(rebuildsBeforeIntraBrick),
                     static_cast<unsigned long long>(rebuildsAfterIntraBrick),
                     static_cast<unsigned long long>(rebuildsAfterBoundaryCross));
        return false;
    }

    // Switching WALK -> FLY via advanceSurfaceExplorer deactivates volumetric collision with zero rebuilds.
    SurfaceExplorer transitionFlyer = probeExplorer;
    transitionFlyer.flying = true;
    transitionFlyer.altitudeMeters = 8.0;
    SurfaceMotion flightMotion{};
    flightMotion.forward = 1.0;
    flightMotion.cruiseMetersPerSecond = 24.0;
    advanceSurfaceExplorer(collision, transitionFlyer, flightMotion, testEarthRadiusMeters, 9.81,
                           maximumSurfaceAltitudeMeters, 0.1, &volumetricRelief);
    if (collision.hasActiveVolumetricTerrainCollision() ||
        collision.terrainRebuildCount() != rebuildsAfterBoundaryCross) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: WALK->FLY transition retained active collision or rebuilt\n");
        return false;
    }

    auto moltenPlanetary = std::make_shared<PlanetarySurfaceRelief>(*gentlePlanetary);
    moltenPlanetary->hasAuthoritativeMoltenSurface = true;
    SurfaceRelief moltenRelief{.planetaryCells = moltenPlanetary, .baseRevision = 2U, .revision = 2U};
    const auto moltenMove =
        collision.move(probeExplorer, &moltenRelief, testEarthRadiusMeters,
                       {probeExplorer.chartMeters.x, groundMeters + 0.03, probeExplorer.chartMeters.y}, {0.0, 0.0, 0.0},
                       0.0, 0.0, false, 9.81, 0.10);
    if (!collision.hasActiveVolumetricTerrainCollision() || !moltenMove.onGround) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: molten planet failed to stay on volumetric collision\n");
        return false;
    }

    auto bolideLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    bolideLedger->ledgerRevision = 1U;
    const glm::dvec3 centerUnit = surfaceGroundDirection(probeExplorer, testEarthRadiusMeters);
    surfaceBolides::PersistentBolideCraterEdit craterEdit{};
    craterEdit.crater.centerDirectionX = static_cast<float>(centerUnit.x);
    craterEdit.crater.centerDirectionY = static_cast<float>(centerUnit.y);
    craterEdit.crater.centerDirectionZ = static_cast<float>(centerUnit.z);
    craterEdit.crater.rimRadiusMeters = 25.0f;
    craterEdit.crater.excavationDepthMeters = 4.0f;
    craterEdit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(craterEdit.crater);
    craterEdit.planetRadiusMeters = testEarthRadiusMeters;
    craterEdit.outerBoundingRadiusMeters = 45.0;
    craterEdit.minimumNormalDot = std::cos(45.0 / testEarthRadiusMeters);
    static_cast<void>(bolideLedger->craters.append(craterEdit));
    SurfaceRelief bolideRelief{
        .planetaryCells = gentlePlanetary, .liveBolideCraters = bolideLedger, .baseRevision = 3U, .revision = 3U};
    const double craterGroundMeters =
        readSurfaceExplorerGroundElevationMeters(probeExplorer, testEarthRadiusMeters, &bolideRelief);
    const auto bolideMove =
        collision.move(probeExplorer, &bolideRelief, testEarthRadiusMeters,
                       {probeExplorer.chartMeters.x, craterGroundMeters + 0.05, probeExplorer.chartMeters.y},
                       {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.10);
    if (!collision.hasActiveVolumetricTerrainCollision() || !bolideMove.onGround ||
        !(bolideMove.feetMeters.y < groundMeters - 1.0)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: live bolide crater failed to remain in 3D volumetric collision or "
                     "excavate floor (active=%d onGround=%d craterFeet=%.3f dryGround=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(bolideMove.onGround), bolideMove.feetMeters.y, groundMeters);
        return false;
    }

    static_cast<void>(collision.move(probeExplorer, &volumetricRelief, testEarthRadiusMeters, probeFeet,
                                     {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05));
    if (!collision.hasActiveVolumetricTerrainCollision()) {
        return false;
    }

    // Polar consolidated sea-ice WALK collision parity: 0.0 m extra snow/glacier thickness and 2D patch fallback.
    auto seaIcePlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                            .baseElevationMeters = -80.0,
                                                                            .eastSlopeGradient = 0.0,
                                                                            .surfaceTemperatureKelvin = 252.0f,
                                                                            .snowIceFraction = 0.92f,
                                                                            .glacierFraction = 0.85f,
                                                                        });
    const std::size_t cellCount = seaIcePlanetary->grid->totalCellCount;
    seaIcePlanetary->hasAuthoritativeSurfaceWater = true;
    seaIcePlanetary->hasAuthoritativeSeaIce = true;
    seaIcePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 80.0f);
    seaIcePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    seaIcePlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.99f);
    seaIcePlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 2.4f);
    refreshPlanetarySurfaceReliefBounds(*seaIcePlanetary);
    const SurfaceRelief seaIceRelief{.planetaryCells = seaIcePlanetary, .baseRevision = 4U, .revision = 4U};

    std::uint32_t seaIceHint = invalidDelaunayTriangleHint;
    glm::dvec2 seaIceChartMeters{0.0, 0.0};
    surfaceVolumetricTerrain::VolumetricTerrainColumnContext seaIceColumn{};
    for (int probeStep = 0; probeStep < 24; ++probeStep) {
        seaIceChartMeters = {static_cast<double>(probeStep) * 3.0, 0.0};
        seaIceColumn = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(
            probeExplorer, *seaIcePlanetary, testEarthRadiusMeters, seaIceChartMeters, seaIceHint, 0.25, 1.0);
        if (seaIceColumn.consolidatedSeaIce) {
            break;
        }
    }
    if (!seaIceColumn.consolidatedSeaIce || seaIceColumn.snowBlanketThicknessMeters != 0.0 ||
        seaIceColumn.glacialBlueIceThicknessMeters != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: consolidated sea ice stacked extra snow/glacier (ice=%d snow=%.3f "
                     "glacier=%.3f)\n",
                     seaIceColumn.consolidatedSeaIce ? 1 : 0, seaIceColumn.snowBlanketThicknessMeters,
                     seaIceColumn.glacialBlueIceThicknessMeters);
        return false;
    }
    const glm::dvec3 seaIceFeet{seaIceChartMeters.x, seaIceColumn.solidBedElevationMeters + 0.03, seaIceChartMeters.y};
    if (!shouldUseVolumetricTerrainCollision(probeExplorer, &seaIceRelief, testEarthRadiusMeters, seaIceFeet)) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: consolidated sea ice dropped volumetric WALK eligibility\n");
        return false;
    }
    const auto seaIceMove = collision.move(probeExplorer, &seaIceRelief, testEarthRadiusMeters, seaIceFeet,
                                           {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.10);
    if (!collision.hasActiveVolumetricTerrainCollision() || !seaIceMove.onGround ||
        std::abs(seaIceMove.feetMeters.y - seaIceColumn.solidBedElevationMeters) > 0.03) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: consolidated sea ice failed unified volumetric support "
                     "(active=%d onGround=%d chart=(%.2f,%.2f) bed=%.3f startY=%.3f endY=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(seaIceMove.onGround), seaIceChartMeters.x, seaIceChartMeters.y,
                     seaIceColumn.solidBedElevationMeters, seaIceFeet.y, seaIceMove.feetMeters.y);
        return false;
    }

    // FLY -> WALK resume inside solid volumetric rock must gently push the player out into air (sdf > 0.0).
    const auto cliffPlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                                 .baseElevationMeters = 120.0,
                                                                                 .eastSlopeGradient = 1.15,
                                                                                 .coarseSiliciclasticMeters = 240.0f,
                                                                                 .fineSiliciclasticMeters = 160.0f,
                                                                                 .lithificationFraction = 0.90f,
                                                                                 .brittleDamage = 0.45f,
                                                                             });
    const SurfaceRelief cliffRelief{.planetaryCells = cliffPlanetary, .baseRevision = 5U, .revision = 5U};
    SurfaceExplorer embeddedWalker = baseExplorer;
    embeddedWalker.flying = false;
    embeddedWalker.chartMeters = {0.0, 0.0};
    const double cliffGroundMeters =
        readSurfaceExplorerGroundElevationMeters(embeddedWalker, testEarthRadiusMeters, &cliffRelief);
    embeddedWalker.altitudeMeters = -1.75; // Buried 1.75 m inside solid cliff bedrock.
    collision.deactivateVolumetricTerrainCollision();
    advanceSurfaceExplorer(collision, embeddedWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                           maximumSurfaceAltitudeMeters, 1.0 / 60.0, &cliffRelief);
    const double escapedFeetMeters =
        readSurfaceExplorerGroundElevationMeters(embeddedWalker, testEarthRadiusMeters, &cliffRelief) +
        embeddedWalker.altitudeMeters;
    std::uint32_t escapeHint = invalidDelaunayTriangleHint;
    const auto escapedColumn = detail::sampleVolumetricColumnWithSlopeGradient(
        embeddedWalker, *cliffPlanetary, testEarthRadiusMeters, embeddedWalker.chartMeters, escapeHint);
    const double escapedFeetSignedDistance = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        escapedColumn, {embeddedWalker.chartMeters.x, escapedFeetMeters, embeddedWalker.chartMeters.y});
    const double escapedHeadSignedDistance = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        escapedColumn,
        {embeddedWalker.chartMeters.x, escapedFeetMeters + static_cast<double>(surfacePlayerHeightMeters),
         embeddedWalker.chartMeters.y});
    if (!(escapedFeetSignedDistance > 0.0) || !(escapedHeadSignedDistance > 0.0)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: FLY->WALK inside-solid escape failed (feetSdf=%.3f headSdf=%.3f "
                     "startGround=%.2f escapedFeet=%.2f)\n",
                     escapedFeetSignedDistance, escapedHeadSignedDistance, cliffGroundMeters, escapedFeetMeters);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::volumetricCollision
