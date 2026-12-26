#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

void resetSurfaceExplorerVisualOffsets(SurfaceExplorer& explorer) noexcept {
    explorer.stepSmoothingOffsetMeters = 0.0;
    explorer.landingDipOffsetMeters = 0.0;
    explorer.landingDipVelocityMetersPerSecond = 0.0;
}

void resetSurfaceExplorerMotionState(SurfaceExplorer& explorer) noexcept {
    resetSurfaceExplorerVisualOffsets(explorer);
    explorer.horizontalVelocityMetersPerSecond = {0.0, 0.0};
}

bool hasActiveSurfaceExplorerTransition(const SurfaceExplorer& explorer) noexcept {
    if (explorer.flying) {
        return explorer.horizontalVelocityMetersPerSecond.x != 0.0 ||
               explorer.horizontalVelocityMetersPerSecond.y != 0.0 || explorer.radialVelocityMetersPerSecond != 0.0;
    }
    return (!explorer.grounded && explorer.insideSurfaceGap) || explorer.stepSmoothingOffsetMeters != 0.0 ||
           explorer.landingDipOffsetMeters != 0.0 || explorer.landingDipVelocityMetersPerSecond != 0.0 ||
           explorer.horizontalVelocityMetersPerSecond.x != 0.0 || explorer.horizontalVelocityMetersPerSecond.y != 0.0;
}

glm::dvec2 updateSurfaceExplorerHorizontalVelocity(glm::dvec2 currentVelocityMetersPerSecond,
                                                   glm::dvec2 desiredVelocityMetersPerSecond, bool grounded,
                                                   double stepSeconds) noexcept {
    if (!(stepSeconds > 0.0)) {
        return currentVelocityMetersPerSecond;
    }
    const double desiredSpeed = glm::length(desiredVelocityMetersPerSecond);
    const bool steering = desiredSpeed > 0.0;
    const bool reversingOnGround =
        grounded && steering && glm::dot(currentVelocityMetersPerSecond, desiredVelocityMetersPerSecond) < 0.0;
    double timeConstantSeconds = airDragTimeConstantSeconds;
    if (grounded) {
        timeConstantSeconds = (steering && !reversingOnGround) ? groundAccelerationTimeConstantSeconds
                                                               : groundDecelerationTimeConstantSeconds;
    } else if (steering) {
        timeConstantSeconds = airSteeringTimeConstantSeconds;
    }
    const double blend = 1.0 - std::exp(-stepSeconds / timeConstantSeconds);
    glm::dvec2 updated =
        currentVelocityMetersPerSecond + (desiredVelocityMetersPerSecond - currentVelocityMetersPerSecond) * blend;
    if (!steering && grounded && glm::length(updated) < horizontalStopSpeedMetersPerSecond) {
        return {0.0, 0.0};
    }
    return updated;
}

glm::dvec3 updateSurfaceExplorerFlightVelocity(glm::dvec3 currentVelocityMetersPerSecond,
                                               glm::dvec3 desiredVelocityMetersPerSecond, double stepSeconds) noexcept {
    if (!(stepSeconds > 0.0)) {
        return currentVelocityMetersPerSecond;
    }
    const double blend = 1.0 - std::exp(-stepSeconds / flightVelocityTimeConstantSeconds);
    glm::dvec3 updated =
        currentVelocityMetersPerSecond + (desiredVelocityMetersPerSecond - currentVelocityMetersPerSecond) * blend;
    if (desiredVelocityMetersPerSecond.x == 0.0 && desiredVelocityMetersPerSecond.y == 0.0 &&
        std::hypot(updated.x, updated.y) < flightStopSpeedMetersPerSecond) {
        updated.x = 0.0;
        updated.y = 0.0;
    }
    if (desiredVelocityMetersPerSecond.z == 0.0 && std::abs(updated.z) < flightStopSpeedMetersPerSecond) {
        updated.z = 0.0;
    }
    return updated;
}

void rotateSurfaceExplorerHorizontalVelocity(const SurfaceExplorer& previous, SurfaceExplorer& candidate) noexcept {
    const glm::dvec3 worldHorizontal = previous.east * candidate.horizontalVelocityMetersPerSecond.x +
                                       previous.south * candidate.horizontalVelocityMetersPerSecond.y;
    candidate.horizontalVelocityMetersPerSecond = {
        glm::dot(worldHorizontal, candidate.east),
        glm::dot(worldHorizontal, candidate.south),
    };
}

double computeLandingDipTargetDepthMeters(double impactSpeedMetersPerSecond) noexcept {
    const double excessSpeed = impactSpeedMetersPerSecond - minimumLandingDipImpactSpeedMetersPerSecond;
    if (!(excessSpeed > 0.0)) {
        return 0.0;
    }
    const double excessSquared = excessSpeed * excessSpeed;
    const double halfSaturationSquared =
        landingDipHalfSaturationSpeedMetersPerSecond * landingDipHalfSaturationSpeedMetersPerSecond;
    return maximumLandingDipMeters * (excessSquared / (excessSquared + halfSaturationSquared));
}

void clampSurfaceExplorerVisualOffsets(SurfaceExplorer& explorer, double radiusMeters,
                                       const SurfaceRelief* relief) noexcept {
    if (explorer.flying) {
        resetSurfaceExplorerVisualOffsets(explorer);
        return;
    }
    if (explorer.stepSmoothingOffsetMeters == 0.0 && explorer.landingDipOffsetMeters == 0.0) {
        return;
    }
    const auto bounds = computeSurfaceEyeVerticalBounds(explorer, radiusMeters, relief);
    const double minimumStepOffset =
        std::min(bounds.maximumOffsetMeters, std::max(-maximumStepSmoothingOffsetMeters, bounds.minimumOffsetMeters));
    explorer.stepSmoothingOffsetMeters =
        std::clamp(explorer.stepSmoothingOffsetMeters, minimumStepOffset, bounds.maximumOffsetMeters);
    explorer.landingDipOffsetMeters = std::clamp(explorer.landingDipOffsetMeters, -maximumLandingDipMeters, 0.0);
    const double combinedOffset = explorer.stepSmoothingOffsetMeters + explorer.landingDipOffsetMeters;
    if (combinedOffset > bounds.maximumOffsetMeters) {
        explorer.stepSmoothingOffsetMeters = bounds.maximumOffsetMeters - explorer.landingDipOffsetMeters;
    } else if (combinedOffset < bounds.minimumOffsetMeters) {
        const double shortfall = bounds.minimumOffsetMeters - combinedOffset;
        const double raisedLandingDip = std::min(0.0, explorer.landingDipOffsetMeters + shortfall);
        const double remainingShortfall = shortfall - (raisedLandingDip - explorer.landingDipOffsetMeters);
        explorer.landingDipOffsetMeters = raisedLandingDip;
        explorer.landingDipVelocityMetersPerSecond = std::max(0.0, explorer.landingDipVelocityMetersPerSecond);
        if (remainingShortfall > 0.0) {
            explorer.stepSmoothingOffsetMeters =
                std::min(bounds.maximumOffsetMeters, explorer.stepSmoothingOffsetMeters + remainingShortfall);
        }
    }
}

double computeClampedVisualEyeOffsetMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                           const SurfaceRelief* relief) noexcept {
    if (explorer.flying || (explorer.stepSmoothingOffsetMeters == 0.0 && explorer.landingDipOffsetMeters == 0.0)) {
        return 0.0;
    }
    const auto bounds = computeSurfaceEyeVerticalBounds(explorer, radiusMeters, relief);
    return std::clamp(explorer.stepSmoothingOffsetMeters + explorer.landingDipOffsetMeters, bounds.minimumOffsetMeters,
                      bounds.maximumOffsetMeters);
}

void updateSurfaceExplorerVerticalFeel(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                                       bool startedOnGround, bool endedOnGround, bool jumping, double stepDeltaMeters,
                                       double impactSpeedMetersPerSecond, double stepSeconds) noexcept {
    if (explorer.flying) {
        resetSurfaceExplorerVisualOffsets(explorer);
        return;
    }
    const bool hardLanding =
        !startedOnGround && endedOnGround && impactSpeedMetersPerSecond >= minimumLandingDipImpactSpeedMetersPerSecond;
    if (hardLanding) {
        explorer.stepSmoothingOffsetMeters = 0.0;
        const double targetDepthMeters = computeLandingDipTargetDepthMeters(impactSpeedMetersPerSecond);
        if (targetDepthMeters > 0.0) {
            const double impulseVelocity =
                std::numbers::e * landingDipNaturalFrequencyRadiansPerSecond * targetDepthMeters;
            explorer.landingDipVelocityMetersPerSecond =
                std::min(explorer.landingDipVelocityMetersPerSecond, -impulseVelocity);
        }
    } else if (endedOnGround && !jumping) {
        const double absoluteStepDeltaMeters = std::abs(stepDeltaMeters);
        if (absoluteStepDeltaMeters >= minimumStepSmoothingDeltaMeters &&
            absoluteStepDeltaMeters <= maximumStepSmoothingTriggerMeters) {
            explorer.stepSmoothingOffsetMeters -= stepDeltaMeters;
        }
    }
    if (stepSeconds > 0.0) {
        if (explorer.stepSmoothingOffsetMeters != 0.0) {
            explorer.stepSmoothingOffsetMeters *= std::exp(-stepSeconds / stepSmoothingTimeConstantSeconds);
            if (std::abs(explorer.stepSmoothingOffsetMeters) < stepSmoothingStopMeters) {
                explorer.stepSmoothingOffsetMeters = 0.0;
            }
        }
        if (explorer.landingDipOffsetMeters != 0.0 || explorer.landingDipVelocityMetersPerSecond != 0.0) {
            constexpr double naturalFrequency = landingDipNaturalFrequencyRadiansPerSecond;
            const double decay = std::exp(-naturalFrequency * stepSeconds);
            const double initialOffset = explorer.landingDipOffsetMeters;
            const double initialVelocity = explorer.landingDipVelocityMetersPerSecond;
            const double combined = initialVelocity + naturalFrequency * initialOffset;
            explorer.landingDipOffsetMeters = (initialOffset + combined * stepSeconds) * decay;
            explorer.landingDipVelocityMetersPerSecond =
                (initialVelocity - naturalFrequency * combined * stepSeconds) * decay;
            if (explorer.landingDipOffsetMeters < -maximumLandingDipMeters) {
                explorer.landingDipOffsetMeters = -maximumLandingDipMeters;
                explorer.landingDipVelocityMetersPerSecond = std::max(0.0, explorer.landingDipVelocityMetersPerSecond);
            }
            if (explorer.landingDipOffsetMeters > 0.0) {
                explorer.landingDipOffsetMeters = 0.0;
                explorer.landingDipVelocityMetersPerSecond = std::min(0.0, explorer.landingDipVelocityMetersPerSecond);
            }
            if (std::abs(explorer.landingDipOffsetMeters) < landingDipStopMeters &&
                std::abs(explorer.landingDipVelocityMetersPerSecond) < landingDipStopVelocityMetersPerSecond) {
                explorer.landingDipOffsetMeters = 0.0;
                explorer.landingDipVelocityMetersPerSecond = 0.0;
            }
        }
    }
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, relief);
}

} // namespace derivean::engine::surfaceExplorer
