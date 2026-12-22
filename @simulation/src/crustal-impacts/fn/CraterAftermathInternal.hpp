#pragma once

#include "crustal-impacts/schema/AzimuthalHarmonicBasis.hpp"
#include "crustal-impacts/schema/CraterAftermathState.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"

namespace derivean::simulation::crustalImpacts {
struct CraterProfileEvaluation;
} // namespace derivean::simulation::crustalImpacts

namespace derivean::simulation::crustalImpacts::detail {

[[nodiscard]] CraterAftermathState resolveCraterAftermathState(const ImpactCraterRecord& crater,
                                                               const PreparedObliqueCraterGeometry& geometry,
                                                               double surfaceGravityMetersPerSecondSquared,
                                                               bool elevationOnly) noexcept;

[[nodiscard]] bool applyPolygonalCraterRimWarp(const PreparedObliqueCraterGeometry& geometry,
                                               const AzimuthalHarmonicBasis& harmonics,
                                               const CraterAftermathState& state, double ellipticalNormalizedRadius,
                                               double warpOuterLimit, double inverseWarpOuterSpan,
                                               double& warpedRadiusOut, double& radialPullbackJacobianOut) noexcept;

void accumulateCraterAftermathPerturbations(const PreparedObliqueCraterGeometry& geometry,
                                            const CraterAftermathState& state, double warpedRadius, double cosineAngle,
                                            double sineAngle, double rawBaseHeight, double safePositiveScale,
                                            double scaledEffectiveRim, double warpOuterLimit, bool elevationOnly,
                                            AzimuthalHarmonicBasis& harmonicsInOut, bool& harmonicsExtendedInOut,
                                            double& aftermathPerturbationMetersInOut,
                                            CraterProfileEvaluation& profileInOut) noexcept;

void applyTwoStageCraterBasinFlooding(const CraterAftermathState& state, double warpedRadius, double scaledEffectiveRim,
                                      double unburiedHeight, bool elevationOnly,
                                      CraterProfileEvaluation& profileInOut) noexcept;

} // namespace derivean::simulation::crustalImpacts::detail
