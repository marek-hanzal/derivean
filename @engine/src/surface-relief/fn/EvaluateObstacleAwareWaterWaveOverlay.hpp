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

// Evaluates and composites obstacle-aware dynamic liquid-ocean waves and breaking foam:
// - When localFlow.carriesObstacleAwareWaves is true, the authoritative 2D shallow-water solver owns all resolved
//   swell wavelengths (lambda >= ~8 m) including reflection, diffraction, and run-up; analytic evaluation suppresses
//   the swell band and adds only high-pass sub-grid chop strictly gated by waveExposureFraction and a 1.5 s ramp from
//   sessionElapsedSeconds = 0.0 (exact 0.0 in enclosed pools, behind rock barriers, and at t = 0).
// - Combines physical shallow-water breaking surf / bore foam with exposure-gated analytic crest breaking foam.
void evaluateObstacleAwareDynamicWaterWaveAndFoam(const LocalSurfaceFlowSnapshot& localFlow,
                                                  const OceanAndSeaIceSurfaceDecomposition& oceanState,
                                                  glm::dvec3 surfaceDirectionUnit, double flowBlendWeight,
                                                  double filterWidthMeters, double& elevationMetersInOut,
                                                  float* breakingFractionOut = nullptr,
                                                  const float* preSampledWaveExposureFraction = nullptr,
                                                  const float* preSampledBreakingFoamFraction = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
