#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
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
    double integratedSquaredRate = 0.0;
    if (state.configuration.enableCrustEvolution && state.configuration.enableTectonicPlates) {
        for (std::size_t index = 0; index < state.cells.size(); ++index) {
            const auto& cell = state.cells[index];
            if (needsFormationResolution(cell)) {
                const double thicknessMeters = cell.thermalLithosphereThicknessMeters;
                const double diffusionSeconds =
                    thicknessMeters * thicknessMeters / oceanicLithosphereThermalDiffusivitySquareMetersPerSecond;
                const double localSeconds =
                    std::min(moltenCrustAssimilationTimescaleSeconds / 16.0,
                             (moltenCrustAssimilationTimescaleSeconds + diffusionSeconds) / 64.0);
                integratedSquaredRate += state.grid->cellAreasSquareMeters[index] / (localSeconds * localSeconds);
            }
        }
    }
    return integratedSquaredRate > 0.0 ? std::sqrt(state.grid->totalSurfaceAreaSquareMeters / integratedSquaredRate)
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
