#pragma once
#include "hydrostatic/schema/RadialIteration.hpp"
#include "hydrostatic/schema/ShellTrial.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <numeric>

namespace derivean::simulation::hydrostatic {
[[nodiscard]] inline MaterialRequest shellRequest(const RadialShell& shell, const RadialLayer& layer) {
    thermodynamics::PhaseConstraints constraints{layer.liquidMassFractions};
    if (layer.specificInternalEnergyJoulesPerKilogram) {
        constraints.internalEnergyJoules =
            world::componentMassKilograms(shell.components) * *layer.specificInternalEnergyJoulesPerKilogram;
    }
    return {shell.components,      std::midpoint(shell.innerMassFraction, shell.outerMassFraction),
            shell.pressurePascals, shell.temperatureKelvin,
            constraints,           layer.specificEntropyJoulesPerKilogramKelvin};
}

[[nodiscard]] std::expected<bool, RadialError> checkPhaseBranches(RadialIteration& iteration,
                                                                  std::span<const ShellTrial> trials);

[[nodiscard]] std::expected<bool, RadialError> finishBranchTrial(RadialIteration& iteration);
} // namespace derivean::simulation::hydrostatic
