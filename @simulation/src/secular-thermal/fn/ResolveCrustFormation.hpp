#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::secularThermal {

// The heat solve freezes lid conductance for one exchange. Resolve first
// load-bearing contact while the magma contribution varies with melt fraction.
// This only selects numerical resolution. All cells always exchange heat.
[[nodiscard]] inline bool needsFormationResolution(const SecularThermalCellState& cell) noexcept {
    return cell.mantleMeltFraction > magmaOceanCouplingLowerMeltFraction &&
           cell.mantleMeltFraction < magmaOceanCouplingUpperMeltFraction &&
           !tectonicPlates::isLocallySolidLithosphereCell(cell);
}

[[nodiscard]] inline double crustFormationStepSeconds(const SecularThermalPlanetState& state) noexcept {
    using namespace crustEvolution;
    // Diffusion time across the existing 100 m seal. Limiting only
    // partially molten cells misses the heat history inherited at entry.
    constexpr double sealSeconds = crustVolatileSealingThicknessMeters * crustVolatileSealingThicknessMeters /
                                   oceanicLithosphereThermalDiffusivitySquareMetersPerSecond;
    double integratedSquaredRate = 0.0;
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
                const double localSeconds = std::min(moltenCrustAssimilationTimescaleSeconds / 16.0,
                                                     sealSeconds / 2.0 + diffusionSeconds / 16.0);
                integratedSquaredRate += state.grid->cellAreasSquareMeters[index] / (localSeconds * localSeconds);
            }
        }
    }
    // Match the magma convective conductance in buildMantleSurfaceExchangeParameters.
    // In the zero-gravity control only molecular conduction remains. Its ordinary
    // heat-flux limit still applies without millions of fictitious sealing steps.
    const double gravityScale = std::cbrt(state.configuration.surfaceGravityMetersPerSecondSquared /
                                          gravity::standardGravityMetersPerSecondSquared);
    return integratedSquaredRate > 0.0 && gravityScale > 0.0
               ? std::sqrt(state.grid->totalSurfaceAreaSquareMeters / integratedSquaredRate) / gravityScale
               : std::numeric_limits<double>::infinity();
}

// Resolve changes across the volatile seal even when a predictor missed
// rapid freezing or remelting. Absolute column changes cannot cancel across
// cells. Reject before committing any of the exchanged inventories.
[[nodiscard]] inline bool resolvedCrustExchange(const SecularThermalPlanetState& state,
                                                const crustEvolution::CrustPlanetState& candidate) noexcept {
    double exchangedVolumeCubicMeters = 0.0;
    for (std::size_t index = 0; index < state.cells.size(); ++index) {
        if (needsFormationResolution(state.cells[index])) {
            exchangedVolumeCubicMeters +=
                state.grid->cellAreasSquareMeters[index] *
                std::abs(candidate.cells[index].crustThicknessMeters - state.crust.cells[index].crustThicknessMeters);
        }
    }
    return exchangedVolumeCubicMeters <=
           0.1 * crustVolatileSealingThicknessMeters * state.grid->totalSurfaceAreaSquareMeters;
}

} // namespace derivean::simulation::secularThermal
