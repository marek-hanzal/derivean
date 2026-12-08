#pragma once

#include <cstddef>
#include <type_traits>

namespace derivean::engine::gpu {

// 64-byte (4 x float4), 16-byte-aligned transient per-edge GPU finite-volume flux record for
// 2-layer SCVT planetary atmosphere dynamics (#384) and conservative tracer advection (#385).
// Single-buffered on GPU VRAM (~7.50 MiB for 122,880 SCVT edges on the default 40,962-cell globe),
// matching PlanetEdgeFlux / PlanetContinuumEdgeFlux sign conventions:
//   - Scalar fluxes (mass [kg/s], total energy [J/s]) are positive from firstCellIndex -> secondCellIndex.
//   - Net normal momentum fluxes [N] multiply outwardFirst (for firstCellIndex) and outwardSecond (for secondCellIndex).
//   - Upwind tangential momentum fluxes [N] are world-space 3D tangent vectors subtracted by firstCellIndex and added by secondCellIndex.
struct alignas(16) GpuPlanetAtmosphereEdgeFlux {
    // float4 #0 (offset 0): Lower layer scalar and net normal momentum fluxes.
    float lowerLayerMassFluxKilogramsPerSecond = 0.0f;
    float lowerLayerTotalEnergyFluxWatts = 0.0f;
    float lowerLayerNetNormalMomentumFluxFirstNewtons = 0.0f;
    float lowerLayerNetNormalMomentumFluxSecondNewtons = 0.0f;

    // float4 #1 (offset 16): Lower layer upwind tangential momentum flux [N].
    float lowerLayerTangentialMomentumFluxComponentX = 0.0f;
    float lowerLayerTangentialMomentumFluxComponentY = 0.0f;
    float lowerLayerTangentialMomentumFluxComponentZ = 0.0f;
    float lowerLayerReserved = 0.0f;

    // float4 #2 (offset 32): Upper layer scalar and net normal momentum fluxes.
    float upperLayerMassFluxKilogramsPerSecond = 0.0f;
    float upperLayerTotalEnergyFluxWatts = 0.0f;
    float upperLayerNetNormalMomentumFluxFirstNewtons = 0.0f;
    float upperLayerNetNormalMomentumFluxSecondNewtons = 0.0f;

    // float4 #3 (offset 48): Upper layer upwind tangential momentum flux [N].
    float upperLayerTangentialMomentumFluxComponentX = 0.0f;
    float upperLayerTangentialMomentumFluxComponentY = 0.0f;
    float upperLayerTangentialMomentumFluxComponentZ = 0.0f;
    float upperLayerReserved = 0.0f;
};

static_assert(
    sizeof(GpuPlanetAtmosphereEdgeFlux) == 64U,
    "GpuPlanetAtmosphereEdgeFlux must be 4 x float4 (64 bytes)"
);
static_assert(
    alignof(GpuPlanetAtmosphereEdgeFlux) == 16U,
    "GpuPlanetAtmosphereEdgeFlux must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<GpuPlanetAtmosphereEdgeFlux>,
    "GpuPlanetAtmosphereEdgeFlux must be trivially copyable for GPU storage buffers"
);
static_assert(offsetof(GpuPlanetAtmosphereEdgeFlux, lowerLayerMassFluxKilogramsPerSecond) == 0U);
static_assert(offsetof(GpuPlanetAtmosphereEdgeFlux, lowerLayerTangentialMomentumFluxComponentX) == 16U);
static_assert(offsetof(GpuPlanetAtmosphereEdgeFlux, upperLayerMassFluxKilogramsPerSecond) == 32U);
static_assert(offsetof(GpuPlanetAtmosphereEdgeFlux, upperLayerTangentialMomentumFluxComponentX) == 48U);

} // namespace derivean::engine::gpu
