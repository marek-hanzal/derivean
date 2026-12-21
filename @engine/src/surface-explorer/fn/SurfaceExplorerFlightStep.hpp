#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double maximumReliefElevationMeters(const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    double maximumElevation = surfaceVoxelColumnElevationMeters(relief->reference);
    if (relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        const auto& planetary = *relief->planetaryCells;
        maximumElevation = planetary.maximumTopLayer * surfaceVoxelHeightMeters;
        // Include conservative regional Stage A/B peak and crater rim envelope so free-air flight never
        // skips terrain collision checks above elevated regional relief.
        if (planetary.hasImpactCraters || (planetary.usesCrustalSurfaceGrid && !planetary.isUniformElevation)) {
            maximumElevation += 2'500.0;
        } else if (planetary.hasSolidifiedBasaltCrust) {
            maximumElevation += 12.0;
        }
    }
    if (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        maximumElevation = std::max(maximumElevation, relief->localFlow->maximumElevationMeters);
    }
    return maximumElevation;
}

// Computes an exact free-air flight substep when flying safely above local terrain (checked at midpoint and endpoint);
// returns empty when approaching within four meters of terrain so Jolt collision takes over seamlessly.
[[nodiscard]] inline std::optional<double> computeFreeAirFlightStepSeconds(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, double feetElevationMeters,
    double freeAirFloorElevationMeters, glm::dvec2 projectedVelocity, double totalVerticalVelocity,
    double remainingSeconds) noexcept {
    if (!explorer.flying || (feetElevationMeters <= freeAirFloorElevationMeters && explorer.altitudeMeters <= 6.0)) {
        return std::nullopt;
    }
    const double horizontalSpeed = glm::length(projectedVelocity);
    const bool aboveAllPeaks = feetElevationMeters > freeAirFloorElevationMeters;
    double freeAirStep = remainingSeconds;
    if (horizontalSpeed > 0.0) {
        const double maximumHorizontalDistance =
            aboveAllPeaks ? (0.5 * reanchorDistanceMeters) : std::clamp(explorer.altitudeMeters * 2.0, 4.0, 2048.0);
        freeAirStep = std::min(freeAirStep, maximumHorizontalDistance / horizontalSpeed);
    }
    if (totalVerticalVelocity < 0.0) {
        const double clearance = aboveAllPeaks ? (feetElevationMeters - freeAirFloorElevationMeters)
                                               : std::max(0.0, explorer.altitudeMeters - 4.0);
        freeAirStep = std::min(freeAirStep, clearance / (-totalVerticalVelocity));
    }
    if (!(freeAirStep > 1.0e-6)) {
        return std::nullopt;
    }
    const bool highSpeedFlight = horizontalSpeed > highSpeedFlightNonBlockingSpeedMetersPerSecond;
    const regionalCrustCascade::RegionalCascadeSamplingOptions highSpeedOptions{
        .anchorDistanceMeters = 0.0,
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
    };
    const double nextFeetElevation = feetElevationMeters + totalVerticalVelocity * freeAirStep;
    bool clearOfTerrain = aboveAllPeaks && nextFeetElevation >= freeAirFloorElevationMeters;
    if (!clearOfTerrain && relief != nullptr) {
        const auto checkClear = [&](double fraction) noexcept {
            const glm::dvec2 sampleChart = explorer.chartMeters + projectedVelocity * (freeAirStep * fraction);
            const glm::dvec3 sampleDirection = glm::normalize(
                surfaceDirectionToWorld(explorer, {sampleChart.x / radiusMeters, 1.0, sampleChart.y / radiusMeters}));
            double sampleGround = 0.0;
            if (highSpeedFlight) {
                std::uint32_t hint = invalidDelaunayTriangleHint;
                sampleGround = surfaceVoxelColumnElevationMeters(
                    sampleSurfaceReliefWithHint(*relief, sampleDirection, hint, nullptr, &highSpeedOptions, nullptr,
                                                true)
                        .column);
            } else {
                sampleGround = sampleSurfaceReliefElevationMeters(*relief, sampleDirection, radiusMeters);
            }
            const double sampleFeet = feetElevationMeters + totalVerticalVelocity * (freeAirStep * fraction);
            return sampleFeet >= sampleGround + 4.0;
        };
        clearOfTerrain = checkClear(0.5) && checkClear(1.0);
    } else if (!clearOfTerrain) {
        clearOfTerrain = nextFeetElevation >= 4.0;
    }
    return clearOfTerrain ? std::optional<double>{freeAirStep} : std::nullopt;
}

inline void synchronizeFlightElevationState(SurfaceExplorer& explorer, double feetElevationMeters,
                                            double maximumAltitudeMeters) noexcept {
    if (!explorer.flying) {
        explorer.hasAbsoluteFlightElevation = false;
        explorer.absoluteFlightElevationMeters = 0.0;
        explorer.synchronizedFlightAltitudeMeters = 0.0;
        return;
    }
    const double clampedAltitudeMeters = std::min(explorer.altitudeMeters, maximumAltitudeMeters);
    const double altitudeReductionMeters = explorer.altitudeMeters - clampedAltitudeMeters;
    explorer.altitudeMeters = clampedAltitudeMeters;
    explorer.absoluteFlightElevationMeters = feetElevationMeters - altitudeReductionMeters;
    explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
    explorer.hasAbsoluteFlightElevation = true;
}

} // namespace derivean::engine::surfaceExplorer
