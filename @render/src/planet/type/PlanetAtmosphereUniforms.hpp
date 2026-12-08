#pragma once

#include <cstddef>
#include <glm/vec4.hpp>
#include <type_traits>

namespace derivean::render::simulation {

// 64-byte (4 x float4) uniform buffer bound at b1, space2 on PlanetContinuumCellUpdate and PlanetRadiativeJump.
// Must match @render/shader/simulation/atmosphere/PlanetAtmosphereUniforms.slang byte-for-byte.
struct alignas(16) PlanetAtmosphereUniforms {
    // x = atmosphereEnabledFlag, y = specificHeatCapacityJoulesPerKilogramKelvin,
    // z = specificGasConstantJoulesPerKilogramKelvin, w = poissonExponent
    glm::vec4 atmosphereFlagsAndThermodynamics{0.0f, 1004.0f, 287.055f, 0.285911f};

    // x = longwaveMassAbsorptionCoefficient [m^2/kg] (includes longwaveDiffusivityFactor),
    // y = shortwaveMassAbsorptionCoefficient [m^2/kg],
    // z = sensibleHeatTransferCoefficient, w = minimumSurfaceWindSpeedMetersPerSecond [m/s]
    glm::vec4 atmosphereOpticalParameters{0.0f, 0.0f, 0.0012f, 1.0f};

    // x = dryConvectiveAdjustmentEnabledFlag, y = convectiveAdjustmentTimescaleSeconds [s],
    // z = minimumAtmosphereTemperatureKelvin [K], w = maximumAtmosphereTemperatureKelvin [K]
    glm::vec4 atmosphereConvectionAndBounds{1.0f, 1800.0f, 2.7255f, 3200.0f};

    // x = surfaceGravityMetersPerSecondSquared [m/s^2], yzw = reserved
    glm::vec4 atmosphereGravityAndReserved{9.80665f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(PlanetAtmosphereUniforms) == 64U, "PlanetAtmosphereUniforms must be 4 x float4 (64 bytes)");
static_assert(alignof(PlanetAtmosphereUniforms) == 16U, "PlanetAtmosphereUniforms must be 16-byte aligned");
static_assert(std::is_trivially_copyable_v<PlanetAtmosphereUniforms>);

} // namespace derivean::render::simulation
