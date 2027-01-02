#pragma once

#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "fluid-continuum/schema/FluidParticleImpulseInjection.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

// Matches Slang UnifiedFluidSimulationUniforms (528 bytes = 33 x 16B std140).
// Drives Layer A 2D Shallow-Water Pipe-Model Clipmap, Layer B 3D PBF/MLS-MPM, and #724 Shoreline Wavelets.
struct alignas(16) UnifiedFluidSimulationUniforms {
    // Current ring west/north origins [m], cell spacing [m], and ring full-reset flag (1.0 = reinitialize from
    // clipmap).
    glm::vec4 currentRingOriginsSpacingAndReset[3]{};
    // Previous ring west/north origins [m], cell spacing [m], and scroll shift valid flag.
    glm::vec4 previousRingOriginsSpacingAndValid[3]{};
    // x: stepDeltaSeconds [s], y: elapsedSimulationSeconds [s],
    // z: surfaceGravityMetersPerSecondSquared [m/s^2], w: ambientAirTemperatureKelvin [K].
    glm::vec4 timingGravityAndAmbientTemperature{0.0f, 0.0f, 9.80665f, 288.15f};
    // xyz: local 3D MLS-MPM Eulerian grid minimum corner in chart meters (east, elevation, south),
    // w: Eulerian grid cell spacing [m].
    glm::vec4 particleGridOriginAndSpacingMeters{0.0f, 0.0f, 0.0f, 2.0f};
    // xyz: observer chart position [m] (east, elevation, south), w: active 3D particle radius limit [m] (80.0).
    glm::vec4 observerChartAndActiveRadiusMeters{0.0f, 0.0f, 0.0f, 80.0f};
    // xy: shoreline wavelet domain origin chart [m] (west, north),
    // z: domain span [m] (512.0), w: wavelet reset flag (1.0 = cold initialize spectrum).
    glm::vec4 waveletOriginSpanAndReset{0.0f, 0.0f, 512.0f, 1.0f};
    // xy: dominant offshore incident wave direction unit vector (east, south),
    // z: offshore significant wave height [m], w: offshore peak angular frequency omega_p [rad/s].
    glm::vec4 offshoreWaveDirectionHeightAndFrequency{1.0f, 0.0f, 0.0f, 0.8f};
    // Baseline catalog row (or explicit material override row):
    // x: referenceDynamicViscosityPascalSeconds, y: yieldStrengthPascals,
    // z: densityKilogramsPerCubicMeter, w: surfaceTensionNewtonsPerMeter.
    glm::vec4 defaultMaterialRheologyParameters{1.0e-3f, 0.0f, 1000.0f, 0.0728f};
    // x: materialOverrideActive (> 0.5 locks both endpoints to override row),
    // y: referenceTemperatureKelvin, z: radiativeCoolingRatePerSecond, w: solidusTemperatureKelvin.
    glm::vec4 materialOverrideThermalParameters{0.0f, 288.15f, 0.0f, 273.15f};
    // x: activationTemperatureKelvin, y: liquidusTemperatureKelvin,
    // z: referenceTemperatureKelvin, w: meltEndpointCoolingRatePerSecond.
    glm::vec4 materialOverrideArrheniusParameters{1800.0f, 273.15f, 293.15f, 0.015f};
    // High-temperature silicate melt catalog endpoint (equals baseline row when materialOverrideActive > 0.5):
    // x: referenceDynamicViscosityPascalSeconds, y: yieldStrengthPascals,
    // z: densityKilogramsPerCubicMeter, w: surfaceTensionNewtonsPerMeter.
    glm::vec4 meltMaterialRheologyParameters{120.0f, 450.0f, 2700.0f, 0.35f};
    // x: activationTemperatureKelvin, y: liquidusTemperatureKelvin,
    // z: referenceTemperatureKelvin, w: solidusTemperatureKelvin.
    glm::vec4 meltMaterialThermalAndArrheniusParameters{16000.0f, 1450.0f, 1420.0f, 1240.0f};
    // x: featureFlags bitmask, y: activeImpulseInjectionCount,
    // z: simulationControlBits (bit0=bandAActive, bit1=coldParticleReset, bit2=clearParticleGridAndCounters,
    //    bit3=clearMassExchangeBuffer), w: simulationSubstepIndex.
    glm::uvec4 simulationFlagsAndCounts{0U, 0U, 0U, 0U};
    // Up to 4 explicit physical fluid impulse/source injections (4 x 64B = 256B).
    std::array<engine::fluidContinuum::FluidParticleImpulseInjection,
               engine::fluidContinuum::maximumFluidImpulseInjectionsPerStep>
        impulseInjections{};
};

static_assert(sizeof(UnifiedFluidSimulationUniforms) == 528U && alignof(UnifiedFluidSimulationUniforms) == 16U);

} // namespace derivean::render::unifiedFluid
