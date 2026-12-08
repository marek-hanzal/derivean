#include "settling-enthalpy/fn/EvaluateCoupledSettling.hpp"

#include "settling-enthalpy/fn/EvaluateSettlingRegion.hpp"

namespace derivean::simulation::settlingEnthalpy {

std::optional<CoupledSettlingState> evaluateCoupledSettling(
    const CoupledSettlingConfiguration& configuration, double elapsedSeconds
) {
    if (configuration.sphere.shellCount < 2U) {
        return std::nullopt;
    }
    const auto region = evaluateSettlingRegion(configuration, elapsedSeconds, configuration.sphere.shellCount - 2U);
    if (!region) {
        return std::nullopt;
    }
    return CoupledSettlingState{region->shells.front(), region->shells.back(),
        region->lowestInteriorFaceInwardDispersedMassKilograms, region->lowestInteriorFaceInwardEnthalpyJoules,
        region->initial.thermalEnthalpyJoules, region->initial.gravitationalEnergyJoules, region->current.gravitationalEnergyJoules};
}

} // namespace derivean::simulation::settlingEnthalpy
