#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::gpu {

constexpr std::uint32_t kGpuSurfaceProbePatchDimension = 32U;
constexpr std::size_t kGpuSurfaceProbePatchCellCount =
    static_cast<std::size_t>(kGpuSurfaceProbePatchDimension) * kGpuSurfaceProbePatchDimension; // 1024 cells
constexpr float kGpuSurfaceProbePatchSpacingMeters = 0.125f;       // Fine patch spacing [m]
constexpr float kGpuSurfaceProbeCoarsePatchSpacingMeters = 1.0f;   // Coarse max-pooled patch spacing [m]
constexpr float kGpuSurfaceProbeFinePatchHalfSpanMeters =
    0.5f * static_cast<float>(kGpuSurfaceProbePatchDimension) * kGpuSurfaceProbePatchSpacingMeters;   // +/- 2.0 m
constexpr float kGpuSurfaceProbeCoarsePatchHalfSpanMeters =
    0.5f * static_cast<float>(kGpuSurfaceProbePatchDimension) * kGpuSurfaceProbeCoarsePatchSpacingMeters; // +/- 16.0 m
constexpr std::size_t kGpuSurfaceProbeHeaderByteSize = 128U;

// Inline portion of the GPU wire format, shared by ordinary probes and foot-only resets.
struct GpuSurfaceProbeCollisionPayload {
    float hitFoundFlag = 0.0f;
    float hitEastMeters = 0.0f;
    float hitNorthMeters = 0.0f;
    float hitSurfaceHeightMeters = 0.0f;

    float fluidDepthMeters = 0.0f;
    float temperatureKelvin = 2250.0f;
    float velocityEastMetersPerSecond = 0.0f;
    float velocityNorthMetersPerSecond = 0.0f;

    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;
    float playerFootSurfaceHeightMeters = 0.0f;
    float hitDomainIndex = 0.0f;

    float bedrockElevationMeters = 0.0f;
    float gpuMaterialIndex = 83.0f;
    float solidFraction = 0.0f;
    float poreMoistureFraction = 0.0f;

    // 4 cardinal capsule-perimeter surface heights at +/- 0.32 m around player feet.
    float footEastSurfaceHeightMeters = 0.0f;
    float footWestSurfaceHeightMeters = 0.0f;
    float footNorthSurfaceHeightMeters = 0.0f;
    float footSouthSurfaceHeightMeters = 0.0f;

    // Live surface physics at player feet (solidFraction, flowEast, flowNorth, materialIndex).
    float footSolidFraction = 1.0f;
    float footFlowVelocityEastMetersPerSecond = 0.0f;
    float footFlowVelocityNorthMetersPerSecond = 0.0f;
    float footGpuMaterialIndex = 83.0f;

    // Authoritative mobile liquid depth under feet [m] and sampled foot/coarse patch center [m].
    // The fine height patches share their D0 alignment with the separate liquid contact patch.
    float footMobileFluidDepthMeters = 0.0f;
    float patchCenterEastMeters = 0.0f;
    float patchCenterNorthMeters = 0.0f;
    float patchValidFlag = 0.0f;

    // The free-surface rate belongs to playerFootSurfaceHeightMeters. Temperature and center height
    // are sampled at the middle of the footprint.
    float footSurfaceRateMetersPerSecond = 0.0f;
    float footTemperatureKelvin = 2250.0f;
    float footCenterSurfaceHeightMeters = 0.0f;
    // Effective viscosity of the crosshair hit's thermodynamic material [Pa*s].
    float hitViscosityPascalSeconds = 0.0f;

    // 32x32 local D0 solid-obstacle curved surface height patch (+/- 2.0 m at 0.125 m spacing, row-major [north*32 + east]).
    std::array<float, kGpuSurfaceProbePatchCellCount> localSolidHeightPatch{};
    // 32x32 coarse conservative max-pooled solid-obstacle patch (+/- 16.0 m at 1.0 m spacing, exact D0/D1 max-pool).
    std::array<float, kGpuSurfaceProbePatchCellCount> coarseSolidHeightPatch{};
    // 32x32 local D0 free-surface curved height patch (+/- 2.0 m at 0.125 m spacing, solid + liquid waves, #127).
    std::array<float, kGpuSurfaceProbePatchCellCount> localSurfaceHeightPatch{};
    // 32x32 coarse conservative max-pooled free-surface patch (+/- 16.0 m at 1.0 m spacing, solid + liquid waves, #127).
    std::array<float, kGpuSurfaceProbePatchCellCount> coarseSurfaceHeightPatch{};
    // Coarse liquid contact. Positive = all wet, depth at maximum surface; negative = all dry; zero = mixed or unavailable.
    std::array<float, kGpuSurfaceProbePatchCellCount> coarseLiquidDepthPatch{};
};

static_assert(offsetof(GpuSurfaceProbeCollisionPayload, hitViscosityPascalSeconds) == kGpuSurfaceProbeHeaderByteSize - sizeof(float));
static_assert(offsetof(GpuSurfaceProbeCollisionPayload, localSolidHeightPatch) == kGpuSurfaceProbeHeaderByteSize);
static_assert(offsetof(GpuSurfaceProbeCollisionPayload, coarseSolidHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeCollisionPayload, localSurfaceHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 2U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeCollisionPayload, coarseSurfaceHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 3U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeCollisionPayload, coarseLiquidDepthPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 4U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(sizeof(GpuSurfaceProbeCollisionPayload) ==
              kGpuSurfaceProbeHeaderByteSize + 5U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(std::is_trivially_copyable_v<GpuSurfaceProbeCollisionPayload>);

} // namespace derivean::engine::gpu
