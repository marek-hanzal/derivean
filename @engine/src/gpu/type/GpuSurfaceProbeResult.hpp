#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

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
// Exact byte size written by SurfaceProbe.comp.slang:
// 128 B header plus five 32x32 float patches (solid and surface at both scales, and coarse liquid contact).
constexpr std::size_t kGpuSurfaceProbeHeaderByteSize = 128U;
constexpr std::size_t kGpuSurfaceProbeGpuByteSize =
    kGpuSurfaceProbeHeaderByteSize + 5U * kGpuSurfaceProbePatchCellCount * sizeof(float);

// GPU compute probe readback struct for crosshair inspection, density-coupled fluid buoyancy,
// and swept 32x32 D0 solid + free-surface wave capsule collision (#110, #127).
struct GpuSurfaceProbeResult {
    // --- GPU payload (kGpuSurfaceProbeGpuByteSize, matches SurfaceProbe.comp.slang byte-for-byte) ---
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

    // Authoritative mobile liquid depth under feet [m] and local 32x32 D0 patch center [m].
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

    // --- CPU-side dispatch metadata (never overwritten by GPU memcpy; binds crosshair hits to their exact ray & anchor) ---
    bool hasRayMetadata = false;
    // True for real GPU crosshair probes and synthetic CPU probes; false for origin-foot-only vertical nadir GPU probes (#112 P2).
    bool hasCrosshairRaySample = true;
    std::uint64_t probeAnchorGeneration = 0ULL;
    float probeRayOriginX = 0.0f;
    float probeRayOriginY = 0.0f;
    float probeRayOriginZ = 0.0f;
    float probeRayDirX = 0.0f;
    float probeRayDirY = 0.0f;
    float probeRayDirZ = -1.0f;
    // Domain 3 sub-cell shift remainder [m] active when this probe was dispatched (strictly in [-32, +32] m).
    // Centers the shared D3 exclusion / horizon clip box at (-domain3RemainderEastMeters, -domain3RemainderNorthMeters).
    float domain3RemainderEastMeters = 0.0f;
    float domain3RemainderNorthMeters = 0.0f;
};

static_assert(offsetof(GpuSurfaceProbeResult, hitViscosityPascalSeconds) == kGpuSurfaceProbeHeaderByteSize - sizeof(float));
static_assert(offsetof(GpuSurfaceProbeResult, localSolidHeightPatch) == kGpuSurfaceProbeHeaderByteSize);
static_assert(offsetof(GpuSurfaceProbeResult, coarseSolidHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeResult, localSurfaceHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 2U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeResult, coarseSurfaceHeightPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 3U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeResult, coarseLiquidDepthPatch) ==
              kGpuSurfaceProbeHeaderByteSize + 4U * kGpuSurfaceProbePatchCellCount * sizeof(float));
static_assert(offsetof(GpuSurfaceProbeResult, hasRayMetadata) == kGpuSurfaceProbeGpuByteSize);

} // namespace derivean::engine::gpu
