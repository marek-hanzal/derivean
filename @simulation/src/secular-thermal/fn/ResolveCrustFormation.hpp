#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::secularThermal {

// The heat solve freezes lid conductance for one exchange. Resolve the varying
// magma conductance through and beyond first load-bearing contact.
// This only selects numerical resolution. All cells always exchange heat.
[[nodiscard]] inline bool needsFormationResolution(const SecularThermalCellState& cell) noexcept {
    return cell.mantleMeltFraction > magmaOceanCouplingLowerMeltFraction &&
           cell.mantleMeltFraction < magmaOceanCouplingUpperMeltFraction;
}

[[nodiscard]] inline double crustFormationStepSeconds(const SecularThermalPlanetState& state) noexcept {
    using namespace crustEvolution;
    // Diffusion time across the existing 100 m seal. Limiting only
    // partially molten cells misses the heat history inherited at entry.
    constexpr double sealSeconds = crustVolatileSealingThicknessMeters * crustVolatileSealingThicknessMeters /
                                   oceanicLithosphereThermalDiffusivitySquareMetersPerSecond;
    double integratedSquaredRate = 0.0;
    double shortestLocalSeconds = std::numeric_limits<double>::infinity();
    if (state.configuration.enableCrustEvolution && state.configuration.enableTectonicPlates) {
        for (std::size_t index = 0; index < state.cells.size(); ++index) {
            const auto& cell = state.cells[index];
            if (cell.mantleMeltFraction >= magmaOceanCouplingUpperMeltFraction) {
                constexpr double hotSeconds = 2.0 * sealSeconds;
                integratedSquaredRate += state.grid->cellAreasSquareMeters[index] / (hotSeconds * hotSeconds);
            } else if (needsFormationResolution(cell)) {
                const double thicknessMeters = cell.thermalLithosphereThicknessMeters;
                const double diffusionSeconds =
                    thicknessMeters * thicknessMeters / oceanicLithosphereThermalDiffusivitySquareMetersPerSecond;
                // Bound the Fourier number of a growing lid. Below the sealing
                // scale the implicit solve still resolves two intervals per seal time.
                const double diffusionLimit = std::max(sealSeconds / 2.0, diffusionSeconds / 64.0);
                const double localSeconds =
                    tectonicPlates::isLocallySolidLithosphereCell(cell)
                        ? diffusionLimit
                        : std::min(moltenCrustAssimilationTimescaleSeconds / 16.0, diffusionLimit);
                shortestLocalSeconds = std::min(shortestLocalSeconds, localSeconds);
                integratedSquaredRate += state.grid->cellAreasSquareMeters[index] / (localSeconds * localSeconds);
            }
        }
    }
    // Match the magma convective conductance in buildMantleSurfaceExchangeParameters.
    // In the zero-gravity control only molecular conduction remains. Its ordinary
    // heat-flux limit still applies without millions of fictitious sealing steps.
    const double gravityScale = std::cbrt(state.configuration.surfaceGravityMetersPerSecondSquared /
                                          gravity::standardGravityMetersPerSecondSquared);
    if (integratedSquaredRate <= 0.0 || gravityScale <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    const double meanSeconds = std::sqrt(state.grid->totalSurfaceAreaSquareMeters / integratedSquaredRate);
    // A single column has 100 times the mean squared-error allowance.
    // Its interval can therefore grow by at most a factor of ten.
    return std::min(meanSeconds, 10.0 * shortestLocalSeconds) / gravityScale;
}

// The silicate donor sees half the net heat from the implicit column,
// radiogenic heating and mantle transport before exchanging matter. Defer
// the exact remainder, never half of a mass or tracer transfer. Taking
// half of the vertical flux alone would double count mantle replenishment.
[[nodiscard]] inline bool centerMantleHeatForCrustExchange(const SecularThermalPlanetState& state,
                                                           SecularThermalSubstepWorkspace& scratch) noexcept {
    bool hasDeferredHeat = false;
    for (std::size_t index = 0; index < state.cells.size(); ++index) {
        const auto& original = state.cells[index];
        auto& energy = scratch.upperMantleEnthalpies[index];
        auto& deferred = scratch.deferredUpperHeatJoulesPerSquareMeter[index];
        deferred = 0.0;
        if (needsFormationResolution(original)) {
            const double midpoint = std::midpoint(energy, original.upperMantleColumnEnthalpyJoulesPerSquareMeter);
            deferred = energy - midpoint;
            hasDeferredHeat = hasDeferredHeat || deferred != 0.0;
            energy = midpoint;
            scratch.upperMantleTemperatures[index] = invertMantleLayerTemperatureFastKelvin(
                energy, buildMantleLayerThermalParameters(scratch.upperMantleColumnMasses[index]),
                scratch.upperMantleTemperatures[index]);
        }
    }
    return hasDeferredHeat;
}

// For a conductive Stefan front dH/dt = K/H, advancing the start
// rate instead of integrating H squared incurs a thickness defect
// (H_end - H_start)^2 / (2 H_start). Below the seal use the finite
// resolution scale. Normalize by this same length to measure relative
// resistance error. Retain the absolute onset guard on unsupported cells.
[[nodiscard]] inline bool completeResolvedCrustExchange(const SecularThermalPlanetState& state,
                                                        SecularThermalSubstepWorkspace& scratch) noexcept {
    double exchangedVolumeCubicMeters = 0.0;
    double integratedRelativeDefect = 0.0;
    constexpr double localTolerance = 0.01;
    constexpr double meanTolerance = localTolerance / 100.0;
    for (std::size_t index = 0; index < state.cells.size(); ++index) {
        if (needsFormationResolution(state.cells[index])) {
            scratch.upperMantleEnthalpies[index] += scratch.deferredUpperHeatJoulesPerSquareMeter[index];
            const double thicknessMeters = state.crust.cells[index].crustThicknessMeters;
            const double changeMeters =
                std::abs(scratch.candidateCrust.cells[index].crustThicknessMeters - thicknessMeters);
            const double relativeChange = changeMeters / std::max(crustVolatileSealingThicknessMeters, thicknessMeters);
            const double relativeDefect = 0.5 * relativeChange * relativeChange;
            if (!(relativeDefect <= localTolerance)) {
                return false;
            }
            const double area = state.grid->cellAreasSquareMeters[index];
            integratedRelativeDefect += area * relativeDefect;
            if (!tectonicPlates::isLocallySolidLithosphereCell(state.cells[index])) {
                exchangedVolumeCubicMeters += area * changeMeters;
            }
        }
    }
    const double area = state.grid->totalSurfaceAreaSquareMeters;
    return integratedRelativeDefect <= meanTolerance * area &&
           exchangedVolumeCubicMeters <= 0.1 * crustVolatileSealingThicknessMeters * area;
}

} // namespace derivean::simulation::secularThermal
