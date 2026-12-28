#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/schema/BlendedShorelineOverlayAttributes.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single-owner bilinear + crisp shoreline attribute sampler for a 2x2 cell neighborhood in LocalSurfaceFlowSnapshot.
[[nodiscard]] BlendedShorelineOverlayAttributes sampleLocalFlowGridAttributes(
    const LocalSurfaceFlowSnapshot& patch, std::size_t southWestIndex, std::size_t southEastIndex,
    std::size_t northWestIndex, std::size_t northEastIndex, double weightEast, double weightSouth,
    double& outPatchElevationMeters) noexcept;

// Evaluates the world-fixed basaltic magma-ocean crust modulation for an already-interpolated local flow point.
// Activates strictly when the snapshot carries valid silicate melting bounds and genuine molten fluid depth/melt;
// returns false (exact 0.000000 perturbation) on synthetic test grids without melting bounds or on dry solid rock.
[[nodiscard]] bool applyMagmaOceanCrustToFlowOverlay(
    const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
    double bulkTemperatureKelvin, double mobileDepthMeters, double liquidMassFraction, double& elevationMetersInOut,
    float& temperatureKelvinInOut, glm::vec3& matteAlbedoRgbInOut, bool hasNearbyMoltenFluid = false,
    bool photometricAreaAverageOnly = false, double solidusTemperatureOverrideKelvin = 0.0,
    double liquidusTemperatureOverrideKelvin = 0.0, double meltPercolationOverride = 0.0,
    float* crustActivityWeightOut = nullptr, glm::vec3* unblendedCrustAlbedoRgbOut = nullptr,
    float* moltenPlateWeightOut = nullptr) noexcept;

// Projects a unit world-space surface direction onto the local flow patch's gnomonic tangent coordinates.
// Fast single dot-product reject skips 99.9% of distant chunks outside the 256 m x 256 m patch.
[[nodiscard]] bool projectDirectionOntoLocalFlowPatch(const LocalSurfaceFlowSnapshot& patch,
                                                      glm::dvec3 surfaceDirection, glm::dvec2& localMetersOut) noexcept;

// Conservative 2D circle-vs-AABB overlap test in the explorer's tangent chart coordinates.
// Determines in O(1) whether a surface chunk or collision tile can touch the active dynamic flow patch.
[[nodiscard]] bool chartBoundsOverlapLocalSurfaceFlow(const LocalSurfaceFlowSnapshot& patch,
                                                      const SurfaceExplorer& explorer, double radiusMeters,
                                                      glm::dvec2 minimumChartMeters,
                                                      glm::dvec2 maximumChartMeters) noexcept;

// Conservative O(1)-grid check for Water flow patches: returns false strictly when every patch cell in the
// 2-cell-padded bounding box of [minimumChartMeters, maximumChartMeters] is dry land (mobileDepthMeters <= 1e-3 m
// and initialWaterMask == 0U), proving the entire chunk is bit-identical to static planetary terrain.
[[nodiscard]] bool chartBoundsOverlapWetWaterFlowCells(const LocalSurfaceFlowSnapshot& patch,
                                                       const SurfaceExplorer& explorer, double radiusMeters,
                                                       glm::dvec2 minimumChartMeters,
                                                       glm::dvec2 maximumChartMeters) noexcept;

// Bilinearly interpolates authoritative dynamic surface-flow elevation, temperature, and strictly matte
// diffuse albedo onto any 0.25 m voxel coordinate, preserving crisp 0.5 m wet/dry shoreline separation and
// composing the world-fixed basaltic magma-ocean crust so Jolt collision, HUD, and chunks agree identically.
[[nodiscard]] bool sampleLocalSurfaceFlowOverlay(
    const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection, double baseElevationMeters,
    float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb, double& outElevationMeters, float& outTemperatureKelvin,
    glm::vec3& outAlbedoRgb, double filterWidthMeters = 0.25, bool photometricAreaAverageOnly = false,
    double* flowOverlayBlendWeightOut = nullptr, glm::vec3* flowOverlayPatchAlbedoOut = nullptr,
    float* blendedMobileDepthMetersOut = nullptr, float* blendedWaveExposureFractionOut = nullptr,
    float* blendedBreakingFoamFractionOut = nullptr, float* blendedSurfaceVelocityEastMetersPerSecondOut = nullptr,
    float* blendedSurfaceVelocitySouthMetersPerSecondOut = nullptr, float* blendedMoltenPlateWeightOut = nullptr,
    float* blendedMoltenBulkTemperatureKelvinOut = nullptr, float* blendedMagmaLiquidMassFractionOut = nullptr,
    bool* hasAuthoritativeMagmaLiquidFractionOut = nullptr, double* patchOverlayBlendWeightOut = nullptr,
    bool gateNonWaterByShorelineOccupancy = false) noexcept;

[[nodiscard]] double sampleLocalSurfaceFlowMobileDepthMeters(const LocalSurfaceFlowSnapshot& patch,
                                                             glm::dvec3 surfaceDirection) noexcept;

// Bilinearly evaluates total active non-water magma thickness (mobile lava + solidified accreted lava) [m] on the
// exact 2x2 cell stencil used by sampleLocalSurfaceFlowOverlay. Returns a positive sentinel when a synthetic magma
// snapshot omits both depth fields so untouched ocean/sea-ice cells with mobileDepth == 0 are never overwritten.
[[nodiscard]] double sampleLocalSurfaceFlowMagmaThicknessMeters(const LocalSurfaceFlowSnapshot& patch,
                                                                glm::dvec3 surfaceDirection) noexcept;

} // namespace derivean::engine::surfaceExplorer
