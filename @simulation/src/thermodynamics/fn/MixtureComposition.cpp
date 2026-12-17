// Cohesive mixture composition accessor and component-law catalog validator (263 lines): manages sparse cell
// component masses, family/key uniqueness invariants, and closed-catalog reaction target validation.
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::thermodynamics {
namespace {
bool isValidLaw(const ComponentLaw& law) {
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

std::span<const BoundComponent> activeComponents(const BoundComposition& composition) {
    if (!composition.overflowComponents.empty()) {
        return composition.overflowComponents;
    }
    return std::span{composition.inlineComponents.data(), composition.inlineCount};
}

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

std::expected<BoundComposition, ThermodynamicError> bindComposition(std::span<const world::ComponentMass> components,
                                                                    const ValidatedLawTable& validatedLaws) {
    using enum ThermodynamicFailure;
    std::array<world::ComponentMass, inlineCompositionCapacity> inlineOrdered{};
    std::vector<world::ComponentMass> overflowOrdered;
    std::span<world::ComponentMass> ordered;
    if (components.size() <= inlineCompositionCapacity) {
        std::copy(components.begin(), components.end(), inlineOrdered.begin());
        ordered = std::span{inlineOrdered.data(), components.size()};
    } else {
        overflowOrdered.assign(components.begin(), components.end());
        ordered = overflowOrdered;
    }
    for (std::size_t index = 1U; index < ordered.size(); ++index) {
        const world::ComponentMass keyEntry = ordered[index];
        std::size_t position = index;
        while (position > 0U && ordered[position - 1U].component > keyEntry.component) {
            ordered[position] = ordered[position - 1U];
            --position;
        }
        ordered[position] = keyEntry;
    }

    BoundComposition composition{};
    composition.maximumPressurePascals = std::numeric_limits<double>::infinity();
    composition.maximumTemperatureKelvin = std::numeric_limits<double>::infinity();
    const bool useOverflow = ordered.size() > inlineCompositionCapacity;
    if (useOverflow) {
        composition.overflowComponents.reserve(ordered.size());
    }

    std::optional<std::uint32_t> previousKey;
    for (const auto& [key, kilograms] : ordered) {
        if (previousKey == key) {
            return std::unexpected(ThermodynamicError{invalidInput, "Duplicate component mass", {key}});
        }
        previousKey = key;
        if (!std::isfinite(kilograms) || kilograms < 0.0) {
            return std::unexpected(
                ThermodynamicError{invalidInput, std::format("Invalid component mass {} kg", kilograms), {key}});
        }
        if (kilograms == 0.0) {
            continue;
        }
        const ComponentLaw* foundLaw = findValidatedComponentLaw(validatedLaws, key);
        if (foundLaw == nullptr) {
            return std::unexpected(ThermodynamicError{unknownComponent, "No law for positive component mass", {key}});
        }
        const double maximumPressure =
            std::min(foundLaw->maximumPressurePascals, foundLaw->equationOfState.maximumPressurePascals);
        const BoundComponent bound{&foundLaw->equationOfState, kilograms, foundLaw->minimumPressurePascals,
                                   maximumPressure};
        if (useOverflow) {
            composition.overflowComponents.push_back(bound);
        } else {
            composition.inlineComponents[composition.inlineCount++] = bound;
        }
        composition.minimumPressurePascals = std::max(composition.minimumPressurePascals, bound.minimumPressurePascals);
        composition.maximumPressurePascals = std::min(composition.maximumPressurePascals, bound.maximumPressurePascals);
        composition.maximumTemperatureKelvin =
            std::min(composition.maximumTemperatureKelvin, foundLaw->equationOfState.maximumTemperatureKelvin);
    }

    composition.totalMassKilograms = world::componentMassKilograms(ordered);
    if (!std::isfinite(composition.totalMassKilograms) || composition.totalMassKilograms <= 0.0) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "A material point requires a positive finite total mass in kg"});
    }
    return composition;
}

std::expected<BoundComposition, ThermodynamicError> bindComposition(std::span<const world::ComponentMass> components,
                                                                    std::span<const ComponentLaw> laws) {
    const auto validatedLaws = validateComponentLaws(laws);
    if (!validatedLaws) {
        return std::unexpected(validatedLaws.error());
    }
    return bindComposition(components, *validatedLaws);
}

std::vector<std::uint32_t> pressureLimitingComponents(const BoundComposition& composition, double pressurePascals) {
    std::vector<std::uint32_t> limiting;
    for (const auto& item : activeComponents(composition)) {
        if (pressurePascals < item.minimumPressurePascals || pressurePascals > item.maximumPressurePascals) {
            limiting.push_back(item.equation->component);
        }
    }
    return limiting;
}

std::vector<std::uint32_t> temperatureLimitingComponents(const BoundComposition& composition,
                                                         double temperatureKelvin) {
    std::vector<std::uint32_t> limiting;
    for (const auto& item : activeComponents(composition)) {
        if (temperatureKelvin < 0.0 || temperatureKelvin > item.equation->maximumTemperatureKelvin) {
            limiting.push_back(item.equation->component);
        }
    }
    return limiting;
}

std::expected<ThermodynamicState, ThermodynamicError> buildThermodynamicState(const BoundComposition& composition,
                                                                              double pressurePascals,
                                                                              double temperatureKelvin,
                                                                              EvaluationPurpose purpose) {
    using enum ThermodynamicFailure;
    const auto items = activeComponents(composition);
    std::vector<ComponentPhases> componentPhases;
    componentPhases.reserve(items.size());

    world::CompensatedSum totalVolume;
    world::CompensatedSum totalEnergy;
    world::CompensatedSum totalEntropy;
    for (const auto& item : items) {
        const auto properties = evaluateMaterialProperties(*item.equation, pressurePascals, temperatureKelvin);
        const double mass = item.massKilograms;
        const double liquidFraction = properties.liquidMassFraction;
        const double solidMass =
            liquidFraction >= 1.0 ? 0.0 : (liquidFraction <= 0.0 ? mass : mass * (1.0 - liquidFraction));
        const double liquidMass = liquidFraction <= 0.0 ? 0.0 : (liquidFraction >= 1.0 ? mass : mass - solidMass);
        const double solidVolume = mass * properties.solidVolumeCubicMetersPerKilogram;
        const double liquidVolume = mass * properties.liquidVolumeCubicMetersPerKilogram;
        world::accumulate(totalVolume, solidVolume + liquidVolume);
        world::accumulate(totalEnergy, mass * properties.specificInternalEnergyJoulesPerKilogram);
        world::accumulate(totalEntropy, mass * properties.specificEntropyJoulesPerKilogramKelvin);
        componentPhases.push_back({item.equation->component, solidMass, liquidMass, solidVolume, liquidVolume,
                                   properties.specificInternalEnergyJoulesPerKilogram});
    }

    const double volumeCubicMeters = world::combined(totalVolume);
    const double internalEnergyJoules = world::combined(totalEnergy);
    const double specificEntropy = world::combined(totalEntropy) / composition.totalMassKilograms;
    const double density = composition.totalMassKilograms / volumeCubicMeters;
    if (!(volumeCubicMeters > 0.0 && std::isfinite(volumeCubicMeters) && density > 0.0 && std::isfinite(density) &&
          std::isfinite(internalEnergyJoules) && std::isfinite(specificEntropy))) {
        return std::unexpected(
            ThermodynamicError{numericalFailure, "Unrepresentable thermodynamic volume, density, energy or entropy"});
    }
    return ThermodynamicState{purpose,           pressurePascals,      temperatureKelvin, density,
                              volumeCubicMeters, internalEnergyJoules, specificEntropy,   std::move(componentPhases)};
}
} // namespace derivean::simulation::thermodynamics
