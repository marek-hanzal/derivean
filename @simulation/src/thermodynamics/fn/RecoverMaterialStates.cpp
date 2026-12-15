#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

namespace derivean::simulation::thermodynamics {

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields, std::span<const ComponentLaw> laws) {
    const std::size_t totalCells = world::cellCount(fields);
    if (fields.componentOffsets.size() != totalCells + 1U || fields.internalEnergyJoules.size() != totalCells) {
        return std::unexpected(MaterialRecoveryError{
            std::nullopt, {ThermodynamicFailure::invalidInput, "Inconsistent material field sizes"}});
    }
    std::vector<ThermodynamicState> states;
    states.reserve(totalCells);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        auto recovered =
            recoverFromVolumeAndEnergy(world::componentsAt(fields, cellIndex), laws,
                                       fields.volumeCubicMeters[cellIndex], fields.internalEnergyJoules[cellIndex]);
        if (!recovered) {
            return std::unexpected(MaterialRecoveryError{cellIndex, std::move(recovered.error())});
        }
        states.push_back(std::move(*recovered));
    }
    return states;
}

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields) {
    return recoverMaterialStates(fields, defaultComponentLaws());
}

} // namespace derivean::simulation::thermodynamics
