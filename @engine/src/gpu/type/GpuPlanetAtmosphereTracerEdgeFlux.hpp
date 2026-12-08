#pragma once

#include <cstddef>
#include <type_traits>

namespace derivean::engine::gpu {

// 16-byte (1 x float4), 16-byte-aligned transient per-edge GPU finite-volume tracer mass flux record
// for 2-layer SCVT Flux-Corrected Transport (#385; Zalesak 1979; LeVeque 2002).
// Single-buffered (~1.88 MiB for 122,880 SCVT edges on the default 40,962-cell globe).
// Fluxes are positive from firstCellIndex -> secondCellIndex and share the exact air mass fluxes
// computed by PlanetAtmosphereEdgeFlux so a uniform mixing ratio stays invariant.
struct alignas(16) GpuPlanetAtmosphereTracerEdgeFlux {
    float lowerLayerLowOrderMassFluxKilogramsPerSecond = 0.0f;
    float lowerLayerAntidiffusiveMassFluxKilogramsPerSecond = 0.0f;
    float upperLayerLowOrderMassFluxKilogramsPerSecond = 0.0f;
    float upperLayerAntidiffusiveMassFluxKilogramsPerSecond = 0.0f;
};

static_assert(
    sizeof(GpuPlanetAtmosphereTracerEdgeFlux) == 16U,
    "GpuPlanetAtmosphereTracerEdgeFlux must be 1 x float4 (16 bytes)"
);
static_assert(
    alignof(GpuPlanetAtmosphereTracerEdgeFlux) == 16U,
    "GpuPlanetAtmosphereTracerEdgeFlux must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<GpuPlanetAtmosphereTracerEdgeFlux>,
    "GpuPlanetAtmosphereTracerEdgeFlux must be trivially copyable for GPU storage buffers"
);
static_assert(offsetof(GpuPlanetAtmosphereTracerEdgeFlux, lowerLayerLowOrderMassFluxKilogramsPerSecond) == 0U);
static_assert(offsetof(GpuPlanetAtmosphereTracerEdgeFlux, lowerLayerAntidiffusiveMassFluxKilogramsPerSecond) == 4U);
static_assert(offsetof(GpuPlanetAtmosphereTracerEdgeFlux, upperLayerLowOrderMassFluxKilogramsPerSecond) == 8U);
static_assert(offsetof(GpuPlanetAtmosphereTracerEdgeFlux, upperLayerAntidiffusiveMassFluxKilogramsPerSecond) == 12U);

} // namespace derivean::engine::gpu
