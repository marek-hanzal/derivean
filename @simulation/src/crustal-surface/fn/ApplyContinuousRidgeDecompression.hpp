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

struct AdiabaticDecompressionMeltColumn {
    double meltColumnThicknessMeters = 0.0;
    double solidusIntersectionDepthMeters = 0.0;
    double solidusIntersectionPressurePascals = 0.0;
    double lithosphereBasePressurePascals = 0.0;
    double meanMeltFraction = 0.0;
};

// Computes EOS-derived basement mantle thermal diffusivity kappa = k / (rho_0 * c_p) [m^2/s].
[[nodiscard]] double computeBasementThermalDiffusivitySquareMetersPerSecond(
    const thermodynamics::MaterialEquationOfState* basementEquation) noexcept;

// Computes the McKenzie & Bickle (1988) adiabatic decompression partial-melt column integral from the base of the
// mechanical lithosphere P_LAB = rho_m * g * H_lith downward to the solidus intersection P_solidus along the mantle
// adiabat T_ad(P) = T_p * exp(alpha * P / (rho_m * c_p)) with exact latent-heat coupling c_p * dT + L * dF =
// (alpha * T / rho) * dP. Vanishes identically when P_LAB >= P_solidus.
[[nodiscard]] AdiabaticDecompressionMeltColumn evaluateAdiabaticDecompressionMeltColumn(
    const thermodynamics::MaterialEquationOfState& mantleEquation, double mantlePotentialTemperatureKelvin,
    double lithosphereThicknessMeters, double mantleDensityKilogramsPerCubicMeter,
    double meltProductDensityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared) noexcept;

// Advances the advected 2D oceanic thermal boundary-layer thickness via DeRivean's closed-form semigroup relaxation
// ODE d(H^2)/dt = lambda_eff(s) * (H_eq_eff(s)^2 - H^2), matching Parsons & Sclater (1977) / Stein & Stein (1992)
// asymptotic plate cooling for solid lids (solidCoherence >= 0.65) and C1-smoothly blending into magma-ocean remelt
// across solidCoherence in [0.35, 0.65] via a cubic Hermite ramp using EOS-derived thermal diffusivity kappa = k /
// (rho_0 * c_p).
void advanceOceanicThermalLithosphereCooling(std::uint32_t cellCount, std::span<const double> fluidMobilityFactors,
                                             double durationSeconds, std::vector<float>& thermalThicknessMetersInOut,
                                             core::WorkQueue* workQueue = nullptr,
                                             const SpeciesPropertyLookup* lookup = nullptr);

// Integrates continuous, timestep-invariant McKenzie (1978) / McKenzie & Bickle (1988) / Langmuir et al. (1992)
// lithospheric stretching, decompression basalt accretion, damage annealing, and Parsons-Sclater cooling across a
// single advection substep.
[[nodiscard]] RidgeDecompressionSubstepSummary applyContinuousRidgeDecompressionSubstep(
    std::uint32_t cellCount, const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double substepDurationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>& cellAccretedMassKilogramsInOut, core::WorkQueue* workQueue = nullptr,
    std::vector<float>* cellSeafloorCreationFractionInOut = nullptr);

} // namespace derivean::simulation::crustalSurface
