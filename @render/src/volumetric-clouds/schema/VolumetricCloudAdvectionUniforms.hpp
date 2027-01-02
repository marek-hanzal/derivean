#pragma once

#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "volumetric-clouds/constant/VolumetricCloudSystemConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricClouds {

// Compact 64-byte sampling header consumed by cloud raymarchers, froxel bakers, and Beer Shadow Maps to sample the
// toroidal 192x192x32 fp16 3D GPU advected density/moisture/orographic cloud volume at any planetary world point.
struct alignas(16) VolumetricCloudAdvectionSamplingUniforms {
    // xy = minimum chart (east, south) meters, z = baseAltitudeMeters, w = inverseHorizontalExtentPerMeter.
    glm::vec4 originChartAltitudeAndInverseExtent{0.0f, 0.0f, 0.0f, 0.0f};
    // x = inverseVerticalExtentPerMeter, y = verticalExtentMeters, z = activeFlag (> 0.5), w = advectionBlendWeight.
    glm::vec4 verticalMetricsAndActiveFlag{0.0f, 6400.0f, 0.0f, 0.0f};
    // xyz = planetary world unit axis matching chart +East, w = planetRadiusMeters.
    glm::vec4 chartEastWorldAndPlanetRadius{1.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = planetary world unit axis matching chart +South, w = elapsedAdvectionSeconds.
    glm::vec4 chartSouthWorldAndElapsedSeconds{0.0f, 0.0f, 1.0f, 0.0f};
};

static_assert(sizeof(VolumetricCloudAdvectionSamplingUniforms) == 64U);
static_assert(alignof(VolumetricCloudAdvectionSamplingUniforms) == 16U);

// Per-step compute uniform block driving StepVolumetricCloudVelocity.comp and StepVolumetricCloudAdvection.comp.
struct alignas(16) VolumetricCloudAdvectionStepUniforms {
    // xy = minimum chart (east, south) meters, z = baseAltitudeMeters, w = verticalExtentMeters.
    glm::vec4 gridOriginChartAndVerticalExtentMeters{0.0f, 0.0f, 0.0f, 6400.0f};
    // xy = previous minimum chart (east, south) meters, z = previousBaseAltitudeMeters, w = stepDeltaSeconds.
    glm::vec4 previousOriginAndStepDeltaSeconds{0.0f, 0.0f, 0.0f, 0.016f};
    // xyz = ambient synoptic wind in chart (east, up, south) [m/s], w = resetBootstrapFlag (> 0.5 reinitializes grid).
    glm::vec4 ambientWindAndBootstrapFlag{12.0f, 0.0f, 3.0f, 1.0f};
    // x = cloudBaseAltitudeMeters, y = cloudThicknessMeters, z = cloudCoverage [0..1], w = orographicMoistureSupply.
    glm::vec4 cloudDeckAndMoistureParameters{1800.0f, 2400.0f, 0.5f, 0.6f};
    // x = activeImpulseCount, y = clipmapAvailableFlag, z = elapsedSimulationSeconds, w = planetRadiusMeters.
    glm::vec4 impulseCountClipmapTimeAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = chartEastWorld, w = reserved.
    glm::vec4 chartEastWorldAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    // xyz = chartUpWorld, w = reserved.
    glm::vec4 chartUpWorldAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz = chartSouthWorld, w = reserved.
    glm::vec4 chartSouthWorldAndReserved{0.0f, 0.0f, 1.0f, 0.0f};
    // Up to 8 interactive 3D impulses:
    // positionAndRadius: xyz = chart (east, altitude, south) meters, w = radiusMeters.
    std::array<glm::vec4, volumetricCloudMaximumImpulses> impulseChartPositionAndRadius{};
    // velocityAndVorticity: xyz = velocityMetersPerSecond, w = vorticityStrengthPerSecond.
    std::array<glm::vec4, volumetricCloudMaximumImpulses> impulseVelocityAndVorticity{};
    // moistureAndBuoyancy: x = moistureDelta, y = thermalBuoyancyMetersPerSecond, zw = reserved.
    std::array<glm::vec4, volumetricCloudMaximumImpulses> impulseMoistureAndBuoyancy{};
    world::SurfaceClipmapUniforms surfaceClipmap{};
};

static_assert(sizeof(VolumetricCloudAdvectionStepUniforms) % 16U == 0U);
static_assert(alignof(VolumetricCloudAdvectionStepUniforms) == 16U);

} // namespace derivean::render::volumetricClouds
