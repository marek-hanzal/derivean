#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool checkTwoRegimeMovementAndChartHysteresis() {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceFlowPatch;

    // 1. Clean 2-regime bounded flight speed envelope [4, 120] m/s with zero altitude explosion.
    const double adjustedLow = adjustSurfaceFlightSpeed(flightMetersPerSecond, -40.0);
    const double adjustedHigh = adjustSurfaceFlightSpeed(flightMetersPerSecond, 40.0);
    const double adjustedInvalid = adjustSurfaceFlightSpeed(24.0, std::numeric_limits<double>::quiet_NaN());
    const double lowAltitudeCruise = computeSurfaceFlightSpeed(flightMetersPerSecond, 10.0, false);
    const double highAltitudeCruise = computeSurfaceFlightSpeed(flightMetersPerSecond, 250'000.0, false);
    const double defaultBoosted = computeSurfaceFlightSpeed(flightMetersPerSecond, 10.0, true);
    const double cappedBoosted = computeSurfaceFlightSpeed(maximumCruiseMetersPerSecond, 250'000.0, true);
    const double cappedVertical = computeSurfaceVerticalFlightSpeed(maximumCruiseMetersPerSecond, 250'000.0, true);
    if (flightMetersPerSecond != 24.0 || adjustedLow != 4.0 || adjustedHigh != 120.0 || adjustedInvalid != 24.0 ||
        lowAltitudeCruise != 24.0 || highAltitudeCruise != 24.0 || defaultBoosted != 60.0 || cappedBoosted != 120.0 ||
        cappedVertical != 120.0) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: bounded flight envelope failed "
                     "(low=%.2f high=%.2f cruiseLow=%.2f cruiseHigh=%.2f boost=%.2f capH=%.2f capV=%.2f)\n",
                     adjustedLow, adjustedHigh, lowAltitudeCruise, highAltitudeCruise, defaultBoosted, cappedBoosted,
                     cappedVertical);
        return false;
    }

    // 2. Pure altitude SWE flow attachment hysteresis (WALK always attached, FLY attach < 140 m / detach > 180 m).
    if (shouldDetachLocalSurfaceFlow(true, false, 0.0) || shouldDetachLocalSurfaceFlow(true, false, 300.0) ||
        shouldDetachLocalSurfaceFlow(false, false, 300.0) || shouldDetachLocalSurfaceFlow(true, true, 179.0) ||
        !shouldDetachLocalSurfaceFlow(true, true, 181.0) || !shouldDetachLocalSurfaceFlow(false, true, 150.0) ||
        !shouldDetachLocalSurfaceFlow(false, true, 140.0) || shouldDetachLocalSurfaceFlow(false, true, 139.0)) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: local flow altitude hysteresis failed\n");
        return false;
    }

    // Build a smooth spherical L2 planet relief at +100 m elevation for flight, walk, and chart tests.
    constexpr double radiusMeters = defaultPlanetReferenceRadiusMeters;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::vector<double> uniformElevations(grid->totalCellCount, 100.0);
    const auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, radiusMeters, uniformElevations, {}, {}, true));
    const SurfaceRelief relief{
        .planetaryCells = planetary,
        .baseRevision = 1U,
        .revision = 1U,
    };

    // 3. Smooth exponential 3D flight acceleration & damping (tau = 0.14 s) + analytical ground clearance (zero Jolt).
    SurfacePlayerCollision collision{};
    SurfaceExplorer flyer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    flyer.flying = true;
    flyer.altitudeMeters = 50.0;
    flyer.pitchRadians = 0.0;
    flyer.yawRadians = 0.0;
    static_cast<void>(alignTerrainChart(flyer, radiusMeters));

    constexpr double frameSeconds = 1.0 / 60.0;
    SurfaceMotion forwardAndUp{};
    forwardAndUp.forward = 1.0;
    forwardAndUp.vertical = 1.0;
    forwardAndUp.cruiseMetersPerSecond = 24.0;
    advanceSurfaceExplorer(collision, flyer, forwardAndUp, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                           frameSeconds, &relief);
    const double singleFrameHorizontalSpeed = glm::length(flyer.horizontalVelocityMetersPerSecond);
    const double singleFrameVerticalSpeed = flyer.radialVelocityMetersPerSecond;
    const double expectedSingleFrameFraction = 1.0 - std::exp(-frameSeconds / flightVelocityTimeConstantSeconds);
    if (!(singleFrameHorizontalSpeed > 0.5 && singleFrameHorizontalSpeed < 6.0) ||
        !(singleFrameVerticalSpeed > 0.5 && singleFrameVerticalSpeed < 6.0) ||
        std::abs(singleFrameVerticalSpeed - 24.0 * expectedSingleFrameFraction) > 0.15) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: flight acceleration not smoothly damped "
                     "(h=%.3f v=%.3f expected=%.3f)\n",
                     singleFrameHorizontalSpeed, singleFrameVerticalSpeed, 24.0 * expectedSingleFrameFraction);
        return false;
    }

    for (int frameIndex = 0; frameIndex < 90; ++frameIndex) {
        advanceSurfaceExplorer(collision, flyer, forwardAndUp, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               frameSeconds, &relief);
    }
    const double steadyHorizontalSpeed = glm::length(flyer.horizontalVelocityMetersPerSecond);
    const double steadyVerticalSpeed = flyer.radialVelocityMetersPerSecond;
    if (std::abs(steadyHorizontalSpeed - 24.0) > 0.35 || std::abs(steadyVerticalSpeed - 24.0) > 0.35) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: flight steady speed did not converge "
                     "(h=%.3f v=%.3f)\n",
                     steadyHorizontalSpeed, steadyVerticalSpeed);
        return false;
    }

    // Release keys: transition flag stays active while exponentially damping to exact 0.0.
    if (!hasActiveSurfaceExplorerTransition(flyer)) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: flying transition flag missing on key release\n");
        return false;
    }
    advanceSurfaceExplorer(collision, flyer, SurfaceMotion{}, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                           frameSeconds, &relief);
    const double dampedHorizontalSpeed = glm::length(flyer.horizontalVelocityMetersPerSecond);
    const double dampedVerticalSpeed = flyer.radialVelocityMetersPerSecond;
    if (!(dampedHorizontalSpeed > 15.0 && dampedHorizontalSpeed < steadyHorizontalSpeed) ||
        !(dampedVerticalSpeed > 15.0 && dampedVerticalSpeed < steadyVerticalSpeed)) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: flight release snapped instead of damping "
                     "(h=%.3f v=%.3f)\n",
                     dampedHorizontalSpeed, dampedVerticalSpeed);
        return false;
    }
    for (int frameIndex = 0; frameIndex < 150; ++frameIndex) {
        advanceSurfaceExplorer(collision, flyer, SurfaceMotion{}, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               frameSeconds, &relief);
    }
    if (hasActiveSurfaceExplorerTransition(flyer) || glm::length(flyer.horizontalVelocityMetersPerSecond) != 0.0 ||
        flyer.radialVelocityMetersPerSecond != 0.0) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: flight failed to damp to exact rest\n");
        return false;
    }

    // Analytical ground-clearance floor during FLY: descending into terrain clamps at >= 2.0 m AGL with 0 Jolt builds.
    flyer.altitudeMeters = 5.0;
    flyer.hasAbsoluteFlightElevation = false;
    SurfaceMotion diveMotion{};
    diveMotion.forward = 1.0;
    diveMotion.vertical = -1.0;
    diveMotion.cruiseMetersPerSecond = 48.0;
    double minimumObservedAltitudeMeters = 1.0e9;
    for (int frameIndex = 0; frameIndex < 90; ++frameIndex) {
        advanceSurfaceExplorer(collision, flyer, diveMotion, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               frameSeconds, &relief);
        minimumObservedAltitudeMeters = std::min(minimumObservedAltitudeMeters, flyer.altitudeMeters);
    }
    if (minimumObservedAltitudeMeters < flightMinimumGroundClearanceMeters - 1.0e-6 ||
        flyer.radialVelocityMetersPerSecond < 0.0 || collision.terrainRebuildCount() != 0U) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: flight ground-clearance floor violated "
                     "(minAlt=%.4f radialV=%.4f joltRebuilds=%llu)\n",
                     minimumObservedAltitudeMeters, flyer.radialVelocityMetersPerSecond,
                     static_cast<unsigned long long>(collision.terrainRebuildCount()));
        return false;
    }

    // 4. Chart re-anchor span (16,384 m) and 25% (2,048 m) boundary hysteresis deadband.
    SurfaceExplorer chartExplorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    static_cast<void>(alignTerrainChart(chartExplorer, radiusMeters));
    const glm::uvec2 initialOrigin = chartExplorer.surfaceGridOriginCells;

    // Oscillate 20 times across the nominal +8,192 m seam inside [+7,500, +9,500] m: strictly zero re-anchors.
    int seamOscillationReanchors = 0;
    for (int cycleIndex = 0; cycleIndex < 20; ++cycleIndex) {
        chartExplorer.chartMeters = {9'500.0, 0.0};
        if (alignTerrainChart(chartExplorer, radiusMeters)) {
            ++seamOscillationReanchors;
        }
        chartExplorer.chartMeters = {7'500.0, 0.0};
        if (alignTerrainChart(chartExplorer, radiusMeters)) {
            ++seamOscillationReanchors;
        }
    }
    if (seamOscillationReanchors != 0 || chartExplorer.surfaceGridOriginCells != initialOrigin) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: chart re-anchored during seam oscillation (count=%d)\n",
                     seamOscillationReanchors);
        return false;
    }

    // Cross beyond 8,192 + 2,048 = 10,240 m: triggers exactly one re-anchor into the neighboring panel.
    chartExplorer.chartMeters = {10'600.0, 0.0};
    const bool crossedEast = alignTerrainChart(chartExplorer, radiusMeters);
    const glm::uvec2 eastPanelOrigin = chartExplorer.surfaceGridOriginCells;
    if (!crossedEast || eastPanelOrigin == initialOrigin || !(chartExplorer.chartMeters.x < -4'000.0)) {
        std::fprintf(stderr,
                     "[FAIL] MovementAndChartHysteresisTests: chart failed to re-anchor past hysteresis band "
                     "(crossed=%d newX=%.1f)\n",
                     crossedEast ? 1 : 0, chartExplorer.chartMeters.x);
        return false;
    }

    // Immediately oscillate back across the seam from the new panel (up to -9,500 m): strictly zero bounce-back!
    int returnOscillationReanchors = 0;
    for (int cycleIndex = 0; cycleIndex < 20; ++cycleIndex) {
        chartExplorer.chartMeters = {-9'500.0, 0.0};
        if (alignTerrainChart(chartExplorer, radiusMeters)) {
            ++returnOscillationReanchors;
        }
        chartExplorer.chartMeters = {-6'000.0, 0.0};
        if (alignTerrainChart(chartExplorer, radiusMeters)) {
            ++returnOscillationReanchors;
        }
    }
    if (returnOscillationReanchors != 0 || chartExplorer.surfaceGridOriginCells != eastPanelOrigin) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: chart bounced back across seam (count=%d)\n",
                     returnOscillationReanchors);
        return false;
    }

    // 5. Walk transition completion: releasing W leaves hasActiveSurfaceExplorerTransition true until damped to 0.0.
    SurfaceExplorer walker = placeSurfaceExplorer({0.0, 0.0, 1.0});
    settleSurfaceLanding(walker, radiusMeters, relief);
    SurfaceMotion walkForward{};
    walkForward.forward = 1.0;
    for (int frameIndex = 0; frameIndex < 20; ++frameIndex) {
        advanceSurfaceExplorer(collision, walker, walkForward, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               frameSeconds, &relief);
    }
    if (!hasActiveSurfaceExplorerTransition(walker) || !(glm::length(walker.horizontalVelocityMetersPerSecond) > 3.5)) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: walk failed to build active transition state\n");
        return false;
    }
    for (int frameIndex = 0; frameIndex < 60 && hasActiveSurfaceExplorerTransition(walker); ++frameIndex) {
        advanceSurfaceExplorer(collision, walker, SurfaceMotion{}, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               frameSeconds, &relief);
    }
    if (hasActiveSurfaceExplorerTransition(walker) || glm::length(walker.horizontalVelocityMetersPerSecond) != 0.0) {
        std::fprintf(stderr, "[FAIL] MovementAndChartHysteresisTests: walk transition did not decay to rest\n");
        return false;
    }

    return true;
}

} // namespace derivean::engine::test
