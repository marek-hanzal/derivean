#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-box/fn/MakeSurfaceVoxelBox.hpp"
#include "surface-voxel-traversal/fn/FindSurfaceVoxelMovementLimit.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

namespace {

[[nodiscard]] glm::dvec3 chartUp(glm::dvec2 position, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{position.x / radiusMeters, 1.0, position.y / radiusMeters});
}

[[nodiscard]] glm::dvec3 chartEast(glm::dvec3 up) noexcept {
    return glm::normalize(glm::dvec3{1.0, 0.0, 0.0} - up.x * up);
}

void reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters) noexcept {
    if (glm::length(explorer.chartMeters) < reanchorDistanceMeters) {
        return;
    }
    const auto positionUp = chartUp(explorer.chartMeters, radiusMeters);
    const auto anchorCells = glm::ivec2(glm::round(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    const auto anchorMeters = glm::dvec2(anchorCells) / static_cast<double>(surfaceCellsPerMeter);
    const auto newUp = chartUp(anchorMeters, radiusMeters);
    const auto newEast = chartEast(newUp);
    const auto newSouth = glm::cross(newEast, newUp);
    const auto worldUp = surfaceDirectionToWorld(explorer, newUp);
    const auto worldEast = surfaceDirectionToWorld(explorer, newEast);
    explorer.south = surfaceDirectionToWorld(explorer, newSouth);
    explorer.up = worldUp;
    explorer.east = worldEast;
    // Rebase on a cell boundary and keep the player's physical position within that grid.
    explorer.surfaceGridOriginCells += glm::uvec2(anchorCells);
    explorer.chartMeters = radiusMeters * glm::dvec2{glm::dot(positionUp, newEast), glm::dot(positionUp, newSouth)} /
        glm::dot(positionUp, newUp);
}

} // namespace

glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept {
    return explorer.east * direction.x + explorer.up * direction.y + explorer.south * direction.z;
}

double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceRelief* relief) noexcept {
    if (!relief) return 0.0;
    const auto worldDirection = surfaceDirectionToWorld(explorer, chartUp(explorer.chartMeters, radiusMeters));
    if (!relief->regions) return sampleSurfaceReliefElevationMeters(*relief, worldDirection, radiusMeters);
    const auto cell = glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    const auto center = readSurfaceVoxelCellCenterMeters(cell) / radiusMeters;
    const auto voxelDirection = surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y});
    return sampleSurfaceReliefElevationMeters(*relief, worldDirection, radiusMeters, voxelDirection);
}

SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceRelief* relief) noexcept {
    const auto up = chartUp(explorer.chartMeters, radiusMeters);
    const auto east = chartEast(up);
    const auto south = glm::cross(east, up);
    const auto forward = east * std::sin(explorer.yawRadians) - south * std::cos(explorer.yawRadians);
    return {
        projectSurfaceChart(explorer.chartMeters, radiusMeters) +
            up * (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + eyeHeightMeters + explorer.altitudeMeters),
        forward * std::cos(explorer.pitchRadians) + up * std::sin(explorer.pitchRadians),
        east * std::cos(explorer.yawRadians) + south * std::sin(explorer.yawRadians), up,
    };
}

void turnSurfaceExplorer(SurfaceExplorer& explorer, double yawRadians, double pitchRadians) noexcept {
    explorer.yawRadians = std::remainder(explorer.yawRadians + yawRadians, 2.0 * std::numbers::pi);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    explorer.pitchRadians = std::clamp(explorer.pitchRadians + pitchRadians, -pitchLimitRadians, pitchLimitRadians);
}

void toggleSurfaceFlight(SurfaceExplorer& explorer) noexcept {
    explorer.flying = !explorer.flying;
    explorer.radialVelocityMetersPerSecond = 0.0;
    if (!explorer.flying) {
        explorer.altitudeMeters = 0.0;
    }
}

void advanceSurfaceExplorer(SurfaceExplorer& explorer, SurfaceMotion motion, double radiusMeters,
    double surfaceGravityMetersPerSecondSquared, double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief) noexcept {
    const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
    const auto view = readSurfaceExplorerView(explorer, radiusMeters);
    const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
    const auto direction = (motion.forward * forward + motion.lateral * view.right) /
        std::max(1.0, std::hypot(motion.forward, motion.lateral));
    const double speed = explorer.flying
        ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond, explorer.altitudeMeters, motion.accelerated)
        : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
    const double radialMotion = glm::dot(direction, view.radialUp) * speed;
    const auto tangent = (direction * speed - radialMotion * view.radialUp) * seconds;
    const auto advanced = view.radialUp + tangent / (radiusMeters + groundElevation + explorer.altitudeMeters);
    const auto previousChart = explorer.chartMeters;
    const auto proposedChart = radiusMeters * glm::dvec2{advanced.x, advanced.z} / advanced.y;
    if (!explorer.flying && motion.jump && explorer.altitudeMeters == 0.0) {
        explorer.radialVelocityMetersPerSecond = jumpMetersPerSecond;
    }
    const bool groundedWalking = !explorer.flying && explorer.altitudeMeters == 0.0 &&
        explorer.radialVelocityMetersPerSecond == 0.0;
    const double stepHeight = groundedWalking ? maximumWalkingStepLayers * surfaceVoxelHeightMeters : 0.0;
    const double commandedVerticalSpeed = motion.vertical *
        std::min(motion.cruiseMetersPerSecond, maximumVerticalFlightMetersPerSecond);
    const auto feetAbovePreviousGround = [&](double elapsed) {
        if (explorer.flying) {
            return std::clamp(explorer.altitudeMeters + (radialMotion + commandedVerticalSpeed) * elapsed, 0.0, maximumAltitudeMeters);
        }
        return explorer.altitudeMeters + (explorer.radialVelocityMetersPerSecond -
            0.5 * surfaceGravityMetersPerSecondSquared * elapsed) * elapsed;
    };

    double allowedFraction = 1.0;
    const auto displacement = proposedChart - previousChart;
    const double distanceMeters = glm::length(displacement);
    if (relief && distanceMeters > 0.0) {
        const double sweepMeters = distanceMeters + wallApproachClearanceMeters;
        const double sweepScale = sweepMeters / distanceMeters;
        const auto blocksMovement = [&](glm::dvec2 position, double fraction) {
            auto sample = explorer;
            sample.chartMeters = position;
            const double heightChange = readSurfaceExplorerGroundElevationMeters(sample, radiusMeters, relief) - groundElevation;
            const double elapsed = seconds * std::min(1.0, fraction * sweepScale);
            // Flat ground supports the feet during a descent. Higher cells require actual clearance.
            return heightChange > std::max(0.0, feetAbovePreviousGround(elapsed)) + stepHeight;
        };
        const double limit = findSurfaceVoxelMovementLimit(previousChart, previousChart + displacement * sweepScale, blocksMovement);
        const double distanceToContact = limit * sweepMeters;
        allowedFraction = std::clamp((distanceToContact - wallApproachClearanceMeters) / distanceMeters, 0.0, 1.0);
    }
    explorer.chartMeters = previousChart + displacement * allowedFraction;
    const double heightChange = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) - groundElevation;
    if (explorer.flying) {
        // The rejected part of forward flight cannot carry the player upward. Space and Ctrl still act on their own.
        const double verticalTravel = seconds * (allowedFraction * radialMotion + commandedVerticalSpeed);
        explorer.altitudeMeters = std::clamp(explorer.altitudeMeters + verticalTravel - heightChange, 0.0, maximumAltitudeMeters);
    } else {
        const double feetElevation = groundedWalking && heightChange >= 0.0 ? 0.0 : feetAbovePreviousGround(seconds);
        explorer.altitudeMeters = std::max(0.0, feetElevation - heightChange);
        explorer.radialVelocityMetersPerSecond = explorer.altitudeMeters > 0.0
            ? explorer.radialVelocityMetersPerSecond - surfaceGravityMetersPerSecondSquared * seconds : 0.0;
    }
    reanchorSurfaceExplorer(explorer, radiusMeters);
}

} // namespace derivean::engine::surfaceExplorer
