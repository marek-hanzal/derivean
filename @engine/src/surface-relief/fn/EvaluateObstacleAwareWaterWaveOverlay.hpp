#pragma once

#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Bilinearly samples authoritative obstacle-aware waveExposureFraction (default 1.0) and shallow-water
// breakingFoamFraction (default 0.0) at surfaceDirection using the exact same projection as SampleLocalSurfaceFlow.
void sampleLocalSurfaceFlowWaveExposureAndFoam(const LocalSurfaceFlowSnapshot& localFlow,
                                               glm::dvec3 surfaceDirectionUnit, float& waveExposureFractionOut,
                                               float& shallowWaterBreakingFoamFractionOut) noexcept;

// Evaluates and composites dynamic liquid-ocean waves and breaking foam:
// - When localFlow.carriesObstacleAwareWaves is true, the authoritative 2D shallow-water solver owns ALL waves,
//   currents, sheltering, diffraction, run-up, and advected breaking foam inside the active SWE disc; analytic CPU
//   JONSWAP chop is NEVER superposed.
//   Representation limit: deep-ocean free-surface active depth is capped at H_max = 16 m (Casulli 1990), so oblique
//   short waves with wavelength lambda << 2 * pi * H_max propagate at shallow-water celerity rather than full
//   deep-water Airy dispersion and sub-Nyquist oblique short-wave evanescence is intentionally unresolved on CPU.
// - Legacy analytic dispersive-wave fallback runs strictly for synthetic snapshots with carriesObstacleAwareWaves ==
//   false.
void evaluateObstacleAwareDynamicWaterWaveAndFoam(const LocalSurfaceFlowSnapshot& localFlow,
                                                  const OceanAndSeaIceSurfaceDecomposition& oceanState,
                                                  glm::dvec3 surfaceDirectionUnit, double flowBlendWeight,
                                                  double filterWidthMeters, double& elevationMetersInOut,
                                                  float* breakingFractionOut = nullptr,
                                                  const float* preSampledWaveExposureFraction = nullptr,
                                                  const float* preSampledBreakingFoamFraction = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
