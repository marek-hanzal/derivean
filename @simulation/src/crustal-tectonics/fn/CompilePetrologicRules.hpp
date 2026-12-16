#pragma once

#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct CompiledReactionRule {
    std::size_t sourceSpeciesIndex = 0U;
    std::size_t meltProductSpeciesIndex = 0U;
    bool hasMeltReaction = false;
    std::size_t metamorphicProductSpeciesIndex = 0U;
    bool hasMetamorphicReaction = false;
    const thermodynamics::MaterialEquationOfState* sourceEquation = nullptr;
    const thermodynamics::MaterialEquationOfState* meltProductEquation = nullptr;
};

[[nodiscard]] std::vector<std::uint32_t> collectReachablePetrologicProductKeys(
    std::span<const thermodynamics::ComponentLaw> laws);

[[nodiscard]] std::vector<CompiledReactionRule> compilePetrologicReactionRules(
    const matter::DenseSpeciesTable& table, std::span<const thermodynamics::ComponentLaw> laws);

} // namespace derivean::simulation::crustalTectonics
