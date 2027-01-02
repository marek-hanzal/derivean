#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::unifiedFluid {

// Read-only GPU encode timing, occupancy, and feature-activation telemetry for the Unified Multi-Scale GPU Fluid
// Pipeline (#789), Shoreline Surface Wavelets (#724), and Analytic Caustics & Underwater God-Rays (#730).
struct UnifiedFluidTelemetry {
    double layerAShallowWaterEncodeMilliseconds = 0.0;
    double layerBParticleSimulationEncodeMilliseconds = 0.0;
    double layerCNarrowRangeSurfaceEncodeMilliseconds = 0.0;
    double shorelineWaveletsEncodeMilliseconds = 0.0;
    double submergedCausticsEncodeMilliseconds = 0.0;
    double underwaterGodRaysEncodeMilliseconds = 0.0;
    std::uint32_t activeThreeDimensionalParticleCount = 0U;
    std::uint32_t shallowWaterSimulationStepCount = 0U;
    std::size_t allocatedGpuBytes = 0U;
    bool shallowWaterActive = false;
    bool shorelineWaveletsActive = false;
    bool narrowRangeSurfaceActive = false;
    bool submergedCausticsActive = false;
    bool cameraSubmergedUnderwater = false;
};

} // namespace derivean::render::unifiedFluid
