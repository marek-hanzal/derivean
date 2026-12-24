#pragma once

#include "surface-relief/schema/BlendedShorelineOverlayAttributes.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/ShorelineBlendCornerSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

inline constexpr float maximumSampledSurfaceFlowVelocityMetersPerSecond = 8.0f;

// Smoothly decays authoritative SWE horizontal surface velocity to 0.0 across the outer 98..128 m blend margin
// while clamping finite components strictly to [-8.0, +8.0] m/s.
[[nodiscard]] inline float resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
    double effectiveBlendWeight, float patchVelocityMetersPerSecond) noexcept {
    if (!std::isfinite(effectiveBlendWeight) || !std::isfinite(patchVelocityMetersPerSecond) ||
        !(effectiveBlendWeight > 0.0)) {
        return 0.0f;
    }
    const double scaledVelocity = effectiveBlendWeight * static_cast<double>(patchVelocityMetersPerSecond);
    return static_cast<float>(std::clamp(scaledVelocity,
                                         -static_cast<double>(maximumSampledSurfaceFlowVelocityMetersPerSecond),
                                         static_cast<double>(maximumSampledSurfaceFlowVelocityMetersPerSecond)));
}

// Single-owner Water patch wet-stencil blend weight: preserves exact 0.25 m static terrain on dry mountain rock
// (all 4 corners dry -> 0.0) while maintaining exact C^0 continuity across wet/dry shoreline boundaries and exact 1.0
// everywhere on wet ocean cells and Magma patches.
[[nodiscard]] inline double resolveLocalFlowOverlayBlendWeight(const LocalSurfaceFlowSnapshot& patch,
                                                               const BlendedShorelineOverlayAttributes& blended,
                                                               double radialBlendWeight) noexcept {
    if (patch.fluidKind != SurfaceFlowFluidKind::Water) {
        return radialBlendWeight;
    }
    return radialBlendWeight * std::clamp(static_cast<double>(blended.wetCornerWeight) * 4.0, 0.0, 1.0);
}

// Single-owner crisp 0.25 m sub-voxel wet/dry shoreline blender shared by SampleLocalSurfaceFlow and
// SampleDynamicFlowCell so Jolt collision, HUD temperature, and voxel geometry agree identically at shores.
[[nodiscard]] BlendedShorelineOverlayAttributes blendFourCornerShorelineOverlayAttributes(
    const std::array<ShorelineBlendCornerSample, 4U>& corners, bool applyLiquidShorelineWetting = false) noexcept;

[[nodiscard]] bool hasValidAmbientMoltenSkinParameters(const LocalSurfaceFlowSnapshot& snapshot) noexcept;

[[nodiscard]] bool hasValidLocalSurfaceFlowSnapshot(const LocalSurfaceFlowSnapshot& snapshot) noexcept;

// Resolves the reference initial radiating temperature [K] used to scale distant hotter molten surfaces.
// Uses the active ocean's initial deep-time lid skin temperature when available, falling back to bulk temperature.
[[nodiscard]] double resolveAmbientMoltenSkinReferenceTemperatureKelvin(
    const LocalSurfaceFlowSnapshot& snapshot) noexcept;

// Computes the smooth skin-temperature cooling gate [gateStartKelvin, gateEndKelvin] for distant static chunks
// outside the active localFlow disc. Static chunks store deep-time Stefan-lid radiating skin temperatures
// (SummarizeSurfaceLid.cpp), where solid rock and locked non-percolating mush (<40% melt) sit well below solidus
// while percolating molten oceans (40-100% melt, including 44%-melt oceans at ~1516-1523 K) sit above solidus.
void computeAmbientMoltenSkinGateKelvin(const LocalSurfaceFlowSnapshot& snapshot, double& meltGateStartKelvinOut,
                                        double& meltGateEndKelvinOut) noexcept;

// Evaluates the CPU-authoritative quiescent radiative skin temperature for distant molten surfaces outside
// the active local patch while leaving cold solid rock and t = 0 states strictly untouched.
// Mirrors resolveSurfaceEmissionRadiance in PlanetSurface.vert.slang verbatim.
[[nodiscard]] float evaluateAmbientQuiescentSkinTemperatureKelvin(const LocalSurfaceFlowSnapshot& snapshot,
                                                                  float staticSurfaceTemperatureKelvin) noexcept;

} // namespace derivean::engine::surfaceExplorer
