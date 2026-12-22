#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

namespace derivean::simulation::crustalImpacts {
namespace detail {

// Disjoint-window evaluation of W(v) = innerSmoothstep(0.05, 0.65, v) * outerTaper((v - 1.15) / span).
void evaluatePolygonalWarpWindow(double warpedRadius, double warpOuterLimit, double inverseWarpOuterSpan,
                                 double& windowOut, double& derivativeOut) noexcept;

// Inverts the exact area-linear forward radial map u^2 = v^2 * (1 + 2 * W(v) * P(theta)) and returns its polar
// Jacobian J(u, theta) = (v/u) * (dv/du) so unmultiplied base crater height preserves flat floors and exact 2D volume.
void invertAreaLinearPolygonalWarp(double ellipticalNormalizedRadius, double warpOuterLimit,
                                   double inverseWarpOuterSpan, double scaledPolygonal, double& warpedRadiusOut,
                                   double& radialPullbackJacobianOut) noexcept;

[[nodiscard]] CraterProfileEvaluation evaluateCraterAftermathCoreAtPolar(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double ellipticalNormalizedRadius,
    double cosineAngle, double sineAngle, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool elevationOnly) noexcept;

[[nodiscard]] CraterProfileEvaluation evaluateCraterAftermathCore(const ImpactCraterRecord& crater,
                                                                  const PreparedObliqueCraterGeometry& geometry,
                                                                  double downrangeMeters, double crossrangeMeters,
                                                                  double surfaceGravityMetersPerSecondSquared,
                                                                  double positiveEjectaVolumeScale,
                                                                  bool elevationOnly) noexcept;

} // namespace detail

// Evaluates volume-conserving physical crater aftermath morphology on top of the smooth analytical profile.
// Unmultiplied base crater height on the area-linear map u^2 = v^2 (1 + 2 W(v) P(theta)) preserves flat complex floors
// and exact 2D displaced volumes; zero-net-volume aftermath perturbations carry pullback-Jacobian weighting, 2-stage
// smooth-max flooding submerges the rough crater consistently, and central-difference slopes match the full surface.
[[nodiscard]] CraterProfileEvaluation evaluateCraterAftermathProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double positiveEjectaVolumeScale = 1.0, bool computeTangentSlopes = true, bool elevationOnly = false) noexcept;

} // namespace derivean::simulation::crustalImpacts
