#pragma once

#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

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
    if (collision.hasActiveVolumetricTerrainCollision() || !moltenMove.onGround) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: molten planet did not fall back to 2D patch\n");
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
    static_cast<void>(collision.move(probeExplorer, &bolideRelief, testEarthRadiusMeters, probeFeet, {0.0, 0.0, 0.0},
                                     0.0, 0.0, false, 9.81, 0.05));
    if (collision.hasActiveVolumetricTerrainCollision()) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: live bolide crater did not fall back to 2D patch\n");
        return false;
    }

    static_cast<void>(collision.move(probeExplorer, &volumetricRelief, testEarthRadiusMeters, probeFeet,
                                     {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05));
    return collision.hasActiveVolumetricTerrainCollision();
}

} // namespace derivean::engine::test::volumetricCollision
