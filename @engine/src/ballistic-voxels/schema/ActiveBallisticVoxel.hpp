#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::ballisticVoxels {

// Shared authoritative 3D ballistic voxel fragment (impact ejecta, surviving meteorite, or coseismic rockfall boulder)
// with closed-form gravitational trajectory, radiative cooling parameters, and 0.25 m target landing footprint.
struct ActiveBallisticVoxel {
    liveSurfaceTime::ExactLiveSurfaceTimestamp launchTimestamp{};
    liveSurfaceTime::ExactLiveSurfaceTimestamp sourceImpactTimestamp{};
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 launchVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 gravityAccelerationWorldMetersPerSecondSquared{0.0, 0.0, 0.0};
    glm::dvec3 targetWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 worldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 worldVelocityMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    glm::quat voxelGridOrientation{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec3 spinAxisUnit{0.0f, 1.0f, 0.0f};
    float spinAngleRadians = 0.0f;
    float spinRateRadiansPerSecond = 0.0f;
    float voxelEdgeMeters = 0.25f;
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 1600.0f;
    float temperatureKelvin = 1600.0f;
    float ambientTemperatureKelvin = 290.0f;
    double radiativeCoolingRateCoefficient = 0.0;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    double launchDelaySeconds = 0.0;
    double ageSeconds = 0.0;
    double flightDurationSeconds = 0.0;
    double maximumLifetimeSeconds = 40.0;
    std::int32_t targetBaseCellX = 0;
    std::int32_t targetBaseCellY = 0;
    std::uint8_t targetSpanCells = 1U;
    std::array<float, 16U> targetCellAddedHeightMeters{};
    double physicalVolumeCubicMeters = 0.0;
    std::uint32_t materialSeed = 0U;
    std::uint8_t bounceCount = 0U;
    std::uint64_t causeHistoryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::size_t pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
    glm::vec3 secondaryMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    float secondaryInitialTemperatureKelvin = 0.0f;
    float secondaryTemperatureKelvin = 0.0f;
    bool pendingLiquidAbsorption = false;
    bool settled = false;
    bool isMacroStreamEvent = false;
};

} // namespace derivean::engine::ballisticVoxels
