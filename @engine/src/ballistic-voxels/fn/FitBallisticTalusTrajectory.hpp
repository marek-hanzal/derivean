#pragma once

#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::ballisticVoxels {

struct BallisticTalusTrajectoryFit {
    glm::dvec3 launchVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    double flightDurationSeconds = 0.0;
};

struct GranularReposeRollConfiguration {
    int maximumSteps = 4;
    int spanCells = 1;
    float voxelEdgeMeters = 0.25f;
    double reposeAllowanceMeters = 0.25;
    std::size_t directionStartOffset = 0U;
    bool rotateDirectionStartPerStep = true;
    double stepEpsilonMeters = 1.0e-6;
};

struct GranularReposeTargetCell {
    std::int32_t baseCellX = 0;
    std::int32_t baseCellY = 0;
};

// Steepest-descent orthogonal granular angle-of-repose talus roll shared by bolide ejecta and coseismic rockfalls.
template <typename SampleFootprintHeightFunction>
[[nodiscard]] GranularReposeTargetCell rollGranularReposeTargetCell(
    std::int32_t initialBaseCellX, std::int32_t initialBaseCellY, const GranularReposeRollConfiguration& configuration,
    SampleFootprintHeightFunction&& sampleFootprintHeightMeters) {
    constexpr std::array<glm::ivec2, 4U> orthogonalOffsets{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    std::int32_t baseCellX = initialBaseCellX;
    std::int32_t baseCellY = initialBaseCellY;
    for (int reposeStep = 0; reposeStep < configuration.maximumSteps; ++reposeStep) {
        const double centerHeightMeters = sampleFootprintHeightMeters(baseCellX, baseCellY);
        const double proposedTopHeightMeters = centerHeightMeters + static_cast<double>(configuration.voxelEdgeMeters);
        double lowestNeighborHeightMeters = centerHeightMeters;
        glm::ivec2 bestNeighbor{baseCellX, baseCellY};
        const std::size_t directionStart =
            configuration.rotateDirectionStartPerStep
                ? ((configuration.directionStartOffset + static_cast<std::size_t>(reposeStep)) & 3U)
                : (configuration.directionStartOffset & 3U);
        for (std::size_t slot = 0U; slot < orthogonalOffsets.size(); ++slot) {
            const glm::ivec2 offset = orthogonalOffsets[(directionStart + slot) & 3U] * configuration.spanCells;
            const double neighborHeightMeters = sampleFootprintHeightMeters(baseCellX + offset.x, baseCellY + offset.y);
            if (neighborHeightMeters < lowestNeighborHeightMeters - 1.0e-6) {
                lowestNeighborHeightMeters = neighborHeightMeters;
                bestNeighbor = {baseCellX + offset.x, baseCellY + offset.y};
            }
        }
        const double excessStepHeightMeters = proposedTopHeightMeters - lowestNeighborHeightMeters;
        if (excessStepHeightMeters > configuration.reposeAllowanceMeters + configuration.stepEpsilonMeters &&
            bestNeighbor != glm::ivec2{baseCellX, baseCellY}) {
            baseCellX = bestNeighbor.x;
            baseCellY = bestNeighbor.y;
        } else {
            break;
        }
    }
    return GranularReposeTargetCell{.baseCellX = baseCellX, .baseCellY = baseCellY};
}

// Solves exact launch velocity so r(t) = r_0 + v_0 * t + 0.5 * g * t^2 lands on targetWorldPositionMeters with zero
// landing snap.
[[nodiscard]] glm::dvec3 computeExactBallisticLaunchVelocity(
    const glm::dvec3& launchWorldPositionMeters, const glm::dvec3& targetWorldPositionMeters,
    const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared, double flightDurationSeconds) noexcept;

// Fits flight duration and exact parabolic launch velocity for an upward-launched ballistic ejecta fragment.
[[nodiscard]] BallisticTalusTrajectoryFit fitUpwardBallisticTalusTrajectory(
    const glm::dvec3& launchWorldPositionMeters, const glm::dvec3& targetWorldPositionMeters,
    const glm::dvec3& chartUpUnit, const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared,
    double surfaceGravityMetersPerSecondSquared, double rawVerticalSpeedMetersPerSecond,
    double minimumFlightDurationSeconds, double maximumFlightDurationSeconds) noexcept;

// Fits flight duration and exact parabolic launch velocity for a cliff-drop coseismic rockfall boulder.
[[nodiscard]] BallisticTalusTrajectoryFit fitCliffDropBallisticTalusTrajectory(
    const glm::dvec3& launchWorldPositionMeters, const glm::dvec3& targetWorldPositionMeters,
    const glm::dvec3& chartUpUnit, const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared,
    double surfaceGravityMetersPerSecondSquared, double staggerDurationOffsetSeconds,
    double minimumFlightDurationSeconds, double maximumFlightDurationSeconds) noexcept;

struct ScheduledBallisticTalusVoxelInputs {
    liveSurfaceTime::ExactLiveSurfaceTimestamp launchTimestamp{};
    liveSurfaceTime::ExactLiveSurfaceTimestamp sourceImpactTimestamp{};
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 targetWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 gravityAccelerationWorldMetersPerSecondSquared{0.0, 0.0, 0.0};
    BallisticTalusTrajectoryFit trajectory{};
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    glm::quat voxelGridOrientation{1.0f, 0.0f, 0.0f, 0.0f};
    float voxelEdgeMeters = 0.25f;
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1100.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 290.0f;
    float ambientTemperatureKelvin = 290.0f;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    double launchDelaySeconds = 0.0;
    std::int32_t targetBaseCellX = 0;
    std::int32_t targetBaseCellY = 0;
    std::uint8_t targetSpanCells = 1U;
    std::array<float, 16U> targetCellAddedHeightMeters{};
    double physicalVolumeCubicMeters = 0.0;
    std::uint32_t materialSeed = 0U;
    glm::vec3 secondaryMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    float secondaryInitialTemperatureKelvin = 0.0f;
    bool pendingLiquidAbsorption = false;
    bool isMacroStreamEvent = false;
};

// Assembles an active ballistic voxel with canonical diffusion-limited radiative cooling rate from fitted trajectory.
[[nodiscard]] ActiveBallisticVoxel buildScheduledBallisticTalusVoxel(
    const ScheduledBallisticTalusVoxelInputs& inputs) noexcept;

} // namespace derivean::engine::ballisticVoxels
