#include "crustal-tectonics/fn/CompilePetrologicRules.hpp"

#include "thermodynamics/fn/ComponentLaws.hpp"

namespace derivean::simulation::crustalTectonics {

std::vector<std::uint32_t> collectReachablePetrologicProductKeys(std::span<const thermodynamics::ComponentLaw> laws) {
    std::vector<std::uint32_t> extraKeys;
    extraKeys.reserve(laws.size());
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (equation.partialMeltProductComponent != 0U && equation.partialMeltDifferentiationFraction > 0.0) {
            const auto* product =
                thermodynamics::findMaterialEquationOfState(laws, equation.partialMeltProductComponent);
            if (product != nullptr && product->conservedChemicalFamily == equation.conservedChemicalFamily) {
                extraKeys.push_back(product->component);
            }
        }
        if (equation.metamorphicProductComponent != 0U && equation.metamorphicTimescaleSeconds > 0.0) {
            const auto* product =
                thermodynamics::findMaterialEquationOfState(laws, equation.metamorphicProductComponent);
            if (product != nullptr && product->conservedChemicalFamily == equation.conservedChemicalFamily) {
                extraKeys.push_back(product->component);
            }
        }
    }
    return extraKeys;
}

std::vector<CompiledReactionRule> compilePetrologicReactionRules(const matter::DenseSpeciesTable& table,
                                                                 std::span<const thermodynamics::ComponentLaw> laws) {
    const std::size_t speciesCount = table.componentKeys.size();
    std::vector<CompiledReactionRule> rules;
    rules.reserve(speciesCount);
    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, table.componentKeys[speciesIndex]);
        if (equation == nullptr) {
            continue;
        }
        CompiledReactionRule rule{};
        rule.sourceSpeciesIndex = speciesIndex;
        rule.sourceEquation = equation;

        if (equation->partialMeltProductComponent != 0U && equation->partialMeltDifferentiationFraction > 0.0) {
            const auto* product =
                thermodynamics::findMaterialEquationOfState(laws, equation->partialMeltProductComponent);
            if (product != nullptr && product->conservedChemicalFamily == equation->conservedChemicalFamily) {
                const std::size_t productIndex = matter::findSpeciesColumnIndex(table, product->component);
                if (productIndex < speciesCount && productIndex != speciesIndex) {
                    rule.meltProductSpeciesIndex = productIndex;
                    rule.meltProductEquation = product;
                    rule.hasMeltReaction = true;
                }
            }
        }
        if (equation->metamorphicProductComponent != 0U && equation->metamorphicTimescaleSeconds > 0.0) {
            const auto* product =
                thermodynamics::findMaterialEquationOfState(laws, equation->metamorphicProductComponent);
            if (product != nullptr && product->conservedChemicalFamily == equation->conservedChemicalFamily) {
                const std::size_t productIndex = matter::findSpeciesColumnIndex(table, product->component);
                if (productIndex < speciesCount && productIndex != speciesIndex) {
                    rule.metamorphicProductSpeciesIndex = productIndex;
                    rule.hasMetamorphicReaction = true;
                }
            }
        }
        if (rule.hasMeltReaction || rule.hasMetamorphicReaction) {
            rules.push_back(rule);
        }
    }
    return rules;
}

} // namespace derivean::simulation::crustalTectonics
