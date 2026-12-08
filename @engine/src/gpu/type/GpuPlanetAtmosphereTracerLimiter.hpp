#pragma once

#include <cstddef>
#include <type_traits>

namespace derivean::engine::gpu {

// 16-byte (1 x float4), 16-byte-aligned transient per-cell Zalesak (1979) Flux-Corrected Transport
// antidiffusive admissibility factors in [0, 1] for 2-layer SCVT atmospheric tracer advection (#385).
// Single-buffered (~0.63 MiB for 40,962 SCVT cells on the default Earth-like globe).
struct alignas(16) GpuPlanetAtmosphereTracerLimiter {
    float lowerLayerPositiveAntidiffusiveFactor = 0.0f;
    float lowerLayerNegativeAntidiffusiveFactor = 0.0f;
    float upperLayerPositiveAntidiffusiveFactor = 0.0f;
    float upperLayerNegativeAntidiffusiveFactor = 0.0f;
};

static_assert(
    sizeof(GpuPlanetAtmosphereTracerLimiter) == 16U,
    "GpuPlanetAtmosphereTracerLimiter must be 1 x float4 (16 bytes)"
);
static_assert(
    alignof(GpuPlanetAtmosphereTracerLimiter) == 16U,
    "GpuPlanetAtmosphereTracerLimiter must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<GpuPlanetAtmosphereTracerLimiter>,
    "GpuPlanetAtmosphereTracerLimiter must be trivially copyable for GPU storage buffers"
);
static_assert(offsetof(GpuPlanetAtmosphereTracerLimiter, lowerLayerPositiveAntidiffusiveFactor) == 0U);
static_assert(offsetof(GpuPlanetAtmosphereTracerLimiter, lowerLayerNegativeAntidiffusiveFactor) == 4U);
static_assert(offsetof(GpuPlanetAtmosphereTracerLimiter, upperLayerPositiveAntidiffusiveFactor) == 8U);
static_assert(offsetof(GpuPlanetAtmosphereTracerLimiter, upperLayerNegativeAntidiffusiveFactor) == 12U);

} // namespace derivean::engine::gpu
