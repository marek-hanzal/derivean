#pragma once

#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr std::uint32_t aerialPerspectiveFroxelWidthTexels = 64U;
inline constexpr std::uint32_t aerialPerspectiveFroxelHeightTexels = 36U;
inline constexpr std::uint32_t aerialPerspectiveFroxelDepthSlices = 32U;
inline constexpr std::uint32_t aerialPerspectiveFroxelThreadGroupSize = 8U;

inline constexpr std::uint32_t atmosphereDirectTransmittanceWidthTexels = 256U;
inline constexpr std::uint32_t atmosphereDirectTransmittanceHeightTexels = 64U;
inline constexpr std::uint32_t atmosphereDirectTransmittanceThreadGroupSize = 8U;

// Matches AtmosphereLookupSamplingUniforms in AtmosphereLookupUniforms.slang byte-for-byte (48 bytes).
struct alignas(16) AtmosphereLookupSamplingUniforms {
    // xy: viewport origin in render-target pixels, zw: inverse viewport extent (1 / width, 1 / height).
    glm::vec4 viewportOriginAndInverseSize{0.0f, 0.0f, 0.0f, 0.0f};
    // x: maximum aerial froxel distance (m), y: inverse maximum distance (1 / m),
    // z: froxel lookup active (> 0.5), w: direct transmittance lookup active (> 0.5).
    glm::vec4 aerialRangeAndLookupFlags{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: precomputed normalized twilight afterglow chromaticity RGB, w: reserved padding.
    glm::vec4 normalizedAfterglowAndReserved{1.0f, 0.55f, 0.25f, 0.0f};
};

static_assert(sizeof(AtmosphereLookupSamplingUniforms) == 48U);

// Matches AerialPerspectiveFroxelBakeUniforms in AtmosphereLookupUniforms.slang byte-for-byte (352 bytes).
struct alignas(16) AerialPerspectiveFroxelBakeUniforms {
    // xyz: unit camera forward direction in local chart coordinates, w: maximum froxel distance (m).
    glm::vec4 localCameraLookAndMaximumDistance{0.0f, 0.0f, -1.0f, 32768.0f};
    // xyz: camera right axis scaled by tangentHalfAngle * aspectRatio in chart space, w: solar luminosity scale.
    glm::vec4 localCameraRightAndSolarLuminosity{1.0f, 0.0f, 0.0f, 0.0f};
    // xyz: camera up axis scaled by tangentHalfAngle in chart space, w: bake active flag (> 0.5).
    glm::vec4 localCameraUpAndActiveFlag{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz: observer position relative to planet center in local chart meters, w: solar angular radius (rad).
    glm::vec4 localObserverAndSolarRadiusRadians{0.0f, 6'371'000.0f, 0.0f, 0.00465f};
    // xyz: unit solar direction in local chart coordinates, w: atmospheric density scale height (m).
    glm::vec4 localSunDirectionAndScaleHeightMeters{0.0f, 1.0f, 0.0f, 8400.0f};
    // x: planet radius (m), y: surface atmospheric pressure scale, z: lunar eclipse umbra depth,
    // w: minimum surface occluder radius (m) (<= 0 falls back to planetRadius - 250 m).
    glm::vec4 planetRadiusAndPressureParameters{6'371'000.0f, 0.0f, 0.0f, 0.0f};
    // xyz: local Moon direction in chart space, w: dark-adapted lunar irradiance scale.
    glm::vec4 localMoonDirectionAndIrradianceScale{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartEastWorldAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 chartUpWorldAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartSouthWorldAndReserved{0.0f, 0.0f, 1.0f, 0.0f};
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(AerialPerspectiveFroxelBakeUniforms) == 352U);

// Matches AtmosphereTransmittanceBakeUniforms in AtmosphereLookupUniforms.slang byte-for-byte (208 bytes).
struct alignas(16) AtmosphereTransmittanceBakeUniforms {
    // x: planet radius (m), y: atmospheric density scale height (m), z: pressure scale, w: bake active (> 0.5).
    glm::vec4 planetRadiusScaleHeightAndPressure{6'371'000.0f, 8400.0f, 0.0f, 0.0f};
    AtmosphericOpticalUniforms atmosphericOptics{};

    [[nodiscard]] bool operator==(const AtmosphereTransmittanceBakeUniforms& other) const noexcept {
        return planetRadiusScaleHeightAndPressure == other.planetRadiusScaleHeightAndPressure &&
               atmosphericOptics == other.atmosphericOptics;
    }
};

static_assert(sizeof(AtmosphereTransmittanceBakeUniforms) == 208U);

} // namespace derivean::render::world
