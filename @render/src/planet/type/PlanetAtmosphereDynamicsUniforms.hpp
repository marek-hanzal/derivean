#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <type_traits>

namespace derivean::render::simulation {

// 64-byte (4 x float4) uniform buffer bound at b0, space2 on PlanetAtmosphereEdgeFlux and PlanetAtmosphereCellUpdate.
// Must match @render/shader/simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang byte-for-byte.
struct alignas(16) PlanetAtmosphereDynamicsUniforms {
    std::uint32_t edgeCount = 0U;
    std::uint32_t cellCount = 0U;
    float substepDeltaSeconds = 0.0f;
    float signedCoriolisAngularVelocityRadiansPerSecond = 0.0f;

    // x = surfaceMomentumDragCoefficient, y = orographicDragCoefficient,
    // z = orographicDragScaleHeightMeters, w = referenceSurfaceElevationMeters
    glm::vec4 dragAndOrographyParameters{0.0020f, 0.0020f, 4000.0f, 0.0f};

    // x = targetLowerLayerMassFraction, y = verticalMassExchangeTimescaleSeconds,
    // z = verticalMomentumMixingTimescaleSeconds, w = upperLayerRayleighDampingTimescaleSeconds
    glm::vec4 verticalExchangeParameters{0.5f, 3600.0f, 86400.0f, 0.0f};

    // x = maximumEdgeOutflowDonorFraction, y = minimumRegularizationColumnMassKilogramsPerSquareMeter,
    // z = adiabaticIndexGamma, w = dynamicsStageModeFlag (0 = disabled, 1 = SSP-RK2 stage 1, 2 = SSP-RK2 stage 2)
    glm::vec4 numericalStabilityParameters{0.15f, 1.0e-3f, 1.4f, 0.0f};
};

static_assert(
    sizeof(PlanetAtmosphereDynamicsUniforms) == 64U,
    "PlanetAtmosphereDynamicsUniforms must be 4 x float4 (64 bytes)"
);
static_assert(
    alignof(PlanetAtmosphereDynamicsUniforms) == 16U,
    "PlanetAtmosphereDynamicsUniforms must be 16-byte aligned"
);
static_assert(std::is_trivially_copyable_v<PlanetAtmosphereDynamicsUniforms>);

} // namespace derivean::render::simulation
