#include "thermodynamics/fn/MixtureComposition.hpp"

#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {

[[nodiscard]] bool isValidLaw(const ComponentLaw& law) {
    return law.evaluate && law.temperatureRange && std::isfinite(law.minimumPressurePascals) &&
           law.minimumPressurePascals >= 0.0 && std::isfinite(law.maximumPressurePascals) &&
           law.maximumPressurePascals >= law.minimumPressurePascals &&
           std::isfinite(law.minimumSpecificInternalEnergyJoulesPerKilogram) &&
           law.equationOfState.component == law.component && isValidMaterialEquationOfState(law.equationOfState);
}

[[nodiscard]] std::optional<ThermodynamicError> validateReactionTarget(const ValidatedLawTable& table,
                                                                       const ComponentLaw& sourceLaw,
                                                                       std::uint32_t targetComponent,
                                                                       bool requireTargetPresent) {
    using enum ThermodynamicFailure;
    if (targetComponent == noComponentKey) {
        return std::nullopt;
    }
    if (targetComponent == sourceLaw.component) {
        return ThermodynamicError{invalidInput, "Reaction target cannot match source component", {sourceLaw.component}};
    }
    const ComponentLaw* targetLaw = findValidatedComponentLaw(table, targetComponent);
    if (targetLaw == nullptr) {
        if (requireTargetPresent) {
            return ThermodynamicError{invalidInput,
                                      "Reaction target component is missing from catalog",
                                      {sourceLaw.component, targetComponent}};
        }
        return std::nullopt;
    }
    const std::uint32_t sourceFamily = sourceLaw.equationOfState.conservedChemicalFamily;
    const std::uint32_t targetFamily = targetLaw->equationOfState.conservedChemicalFamily;
    if (sourceFamily != noComponentKey && targetFamily != noComponentKey && sourceFamily != targetFamily) {
        return ThermodynamicError{invalidInput,
                                  "Reaction target crosses conserved chemical families",
                                  {sourceLaw.component, targetComponent}};
    }
    return std::nullopt;
}

} // namespace

std::expected<ValidatedLawTable, ThermodynamicError> validateComponentLaws(std::span<const ComponentLaw> laws) {
    using enum ThermodynamicFailure;
    ValidatedLawTable table{};
    table.fallbackLaws = laws;
    for (auto current = laws.begin(); current != laws.end(); ++current) {
        if (!isValidLaw(*current)) {
            return std::unexpected(ThermodynamicError{
                invalidInput, "Missing component function or invalid bounds in Pa or J/kg", {current->component}});
        }
        if (current->component < ValidatedLawTable::directLookupCapacity) {
            if (table.directLookup[current->component] != nullptr) {
                return std::unexpected(
                    ThermodynamicError{invalidInput, "Duplicate component law", {current->component}});
            }
            table.directLookup[current->component] = &(*current);
        } else if (std::find_if(laws.begin(), current, [&](const auto& law) {
                       return law.component == current->component;
                   }) != current) {
            return std::unexpected(ThermodynamicError{invalidInput, "Duplicate component law", {current->component}});
        }
    }
    for (const auto& law : laws) {
        if (auto error = validateReactionTarget(table, law, law.equationOfState.partialMeltProductComponent, false)) {
            return std::unexpected(std::move(*error));
        }
        if (auto error = validateReactionTarget(table, law, law.equationOfState.metamorphicProductComponent, false)) {
            return std::unexpected(std::move(*error));
        }
    }
    return table;
}

std::expected<ValidatedLawTable, ThermodynamicError> validateClosedComponentLawCatalog(
    std::span<const ComponentLaw> laws) {
    auto validated = validateComponentLaws(laws);
    if (!validated) {
        return std::unexpected(validated.error());
    }
    for (const auto& law : laws) {
        if (auto error =
                validateReactionTarget(*validated, law, law.equationOfState.partialMeltProductComponent, true)) {
            return std::unexpected(std::move(*error));
        }
        if (auto error =
                validateReactionTarget(*validated, law, law.equationOfState.metamorphicProductComponent, true)) {
            return std::unexpected(std::move(*error));
        }
    }
    return validated;
}

const ComponentLaw* findValidatedComponentLaw(const ValidatedLawTable& validatedLaws,
                                              std::uint32_t componentKey) noexcept {
    if (componentKey < ValidatedLawTable::directLookupCapacity) {
        return validatedLaws.directLookup[componentKey];
    }
    const auto found = std::ranges::find(validatedLaws.fallbackLaws, componentKey, &ComponentLaw::component);
    return found != validatedLaws.fallbackLaws.end() ? &(*found) : nullptr;
}

} // namespace derivean::simulation::thermodynamics
