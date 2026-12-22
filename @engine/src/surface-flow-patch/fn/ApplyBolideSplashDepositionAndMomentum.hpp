#pragma once

#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/schema/BolideSplashCandidateCell.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Computes the largest scale in [0, 1] such that both quadratic*s^2 <= budget and linear*s + quadratic*s^2 <= budget.
[[nodiscard]] double computeBoundedQuadraticEnergyScale(double linearEnergyTermJoules, double quadraticEnergyTermJoules,
                                                        double maximumEnergyBudgetJoules,
                                                        double fallbackScaleWhenZeroQuadratic) noexcept;

// Applies excavated cavity drops, conserved rim mass/enthalpy deposition, bounded shock heating, and
// energy-capped outward radial edge momentum impulses across participating surface-flow patches.
void applyBolideSplashDepositionAndMomentum(
    std::span<LocalSurfaceFlowPatch* const> activePatches, std::span<const BolideSplashCandidateCell> candidateCells,
    const surfaceBolides::LiveBolideImpactEventRecord& impactEvent, const glm::dvec3& impactDirectionUnit,
    double cavityRadiusMeters, double outerRimRadiusMeters, double effectiveCavityDepthMeters,
    double excavatedVolumeCubicMeters, double excavatedMassKilograms, double excavatedEnthalpyJoules,
    double rimWeightedAreaSquareMeters, double effectiveSurfaceKineticEnergyJoules,
    double remainingKineticEnergyBudgetJoules, double* netVolumeChangeCubicMetersOut, double* netMassChangeKilogramsOut,
    double* netEnthalpyChangeJoulesOut, double* depositedShockThermalEnergyJoulesOut) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
