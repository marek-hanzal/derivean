#pragma once

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct RidgeDecompressionSubstepSummary {
    double accretedVolumeCubicMeters = 0.0;
    double accretedMassKilograms = 0.0;
};

// Advances the advected 2D oceanic thermal boundary-layer thickness via DeRivean's closed-form semigroup relaxation
// ODE d(H^2)/dt = lambda_eff(s) * (H_eq_eff(s)^2 - H^2), matching Parsons & Sclater (1977) / Stein & Stein (1992)
// asymptotic plate cooling for solid lids (solidCoherence >= 0.65) and C1-smoothly blending into magma-ocean remelt
// across solidCoherence in [0.35, 0.65] via a cubic Hermite ramp.
void advanceOceanicThermalLithosphereCooling(std::uint32_t cellCount, std::span<const double> fluidMobilityFactors,
                                             double durationSeconds, std::vector<float>& thermalThicknessMetersInOut,
                                             core::WorkQueue* workQueue = nullptr);

// Integrates continuous, timestep-invariant McKenzie (1978) / McKenzie & Bickle (1988) / Langmuir et al. (1992)
// lithospheric stretching, decompression basalt accretion, damage annealing, and Parsons-Sclater cooling across a
// single advection substep.
[[nodiscard]] RidgeDecompressionSubstepSummary applyContinuousRidgeDecompressionSubstep(
    std::uint32_t cellCount, const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double substepDurationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>& cellAccretedMassKilogramsInOut, core::WorkQueue* workQueue = nullptr,
    std::vector<float>* cellSeafloorCreationFractionInOut = nullptr);

} // namespace derivean::simulation::crustalSurface
