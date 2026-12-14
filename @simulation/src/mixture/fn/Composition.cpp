#include "matter/fn/MaterialTotals.hpp"
#include "mixture/fn/ComponentStates.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics::mixture {
namespace {
bool validLaw(const ComponentLaw& law) {
    return law.evaluate && law.temperatureRange && std::isfinite(law.minimumPressurePascals) &&
           law.minimumPressurePascals >= 0 && std::isfinite(law.maximumPressurePascals) &&
           law.maximumPressurePascals >= law.minimumPressurePascals &&
           std::isfinite(law.minimumSpecificInternalEnergyJoulesPerKilogram);
}

bool validRange(const TemperatureRange& range) {
    const double minimum = range.minimumTemperatureKelvin;
    const double maximum = range.maximumTemperatureKelvin;
    if (!(minimum > 0 && maximum >= minimum && std::isfinite(maximum))) {
        return false;
    }
    double previous = 0;
    for (double boundary : range.transitionTemperaturesKelvin) {
        if (!(boundary > previous && boundary >= minimum && boundary <= maximum)) {
            return false;
        }
        previous = boundary;
    }
    return true;
}
} // namespace

Result<Composition> bindComposition(std::span<const world::ComponentMass> components,
                                    std::span<const ComponentLaw> laws) {
    using enum ThermodynamicFailure;
    for (auto current = laws.begin(); current != laws.end(); ++current) {
        if (!validLaw(*current)) {
            return std::unexpected(ThermodynamicError{
                invalidInput, "Missing component function or invalid bounds in Pa or J/kg", {current->component}});
        }
        if (std::find_if(laws.begin(), current, [&](const auto& law) {
                return law.component == current->component;
            }) != current) {
            return std::unexpected(ThermodynamicError{invalidInput, "Duplicate component law", {current->component}});
        }
    }

    std::vector<world::ComponentMass> ordered(components.begin(), components.end());
    std::ranges::sort(ordered, {}, &world::ComponentMass::component);
    Composition composition;
    composition.constituents.reserve(ordered.size());
    std::optional<std::uint32_t> previous;
    for (const auto& [key, kilograms] : ordered) {
        if (previous == key) {
            return std::unexpected(ThermodynamicError{invalidInput, "Duplicate component mass", {key}});
        }
        previous = key;
        if (!std::isfinite(kilograms) || kilograms < 0) {
            return std::unexpected(
                ThermodynamicError{invalidInput, std::format("Invalid component mass {} kg", kilograms), {key}});
        }
        if (kilograms == 0) {
            continue;
        }
        const auto law = std::ranges::find(laws, key, &ComponentLaw::component);
        if (law == laws.end()) {
            return std::unexpected(ThermodynamicError{unknownComponent, "No law for positive component mass", {key}});
        }
        composition.constituents.push_back({&*law, kilograms});
        composition.minimumPressurePascals = std::max(composition.minimumPressurePascals, law->minimumPressurePascals);
        composition.maximumPressurePascals = std::min(composition.maximumPressurePascals, law->maximumPressurePascals);
    }
    composition.kilograms = world::componentMassKilograms(ordered);
    if (!std::isfinite(composition.kilograms) || composition.kilograms <= 0) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "A material point requires a positive finite total mass in kg"});
    }
    return composition;
}

Result<TemperatureRange> commonRange(const Composition& composition, double pressurePascals, EvaluationPurpose purpose,
                                     std::optional<double> requestedTemperatureKelvin) {
    using enum ThermodynamicFailure;
    TemperatureRange common{0, std::numeric_limits<double>::max()};
    for (const auto& constituent : composition.constituents) {
        const auto& law = *constituent.law;
        if (purpose == EvaluationPurpose::occupiedVolume &&
            (pressurePascals < law.minimumPressurePascals || pressurePascals > law.maximumPressurePascals)) {
            return std::unexpected(
                ThermodynamicError{unsupportedState,
                                   std::format("{} Pa outside occupied range [{}, {}] Pa", pressurePascals,
                                               law.minimumPressurePascals, law.maximumPressurePascals),
                                   {law.component}});
        }
        auto range = law.temperatureRange(pressurePascals, purpose);
        if (!range) {
            auto error = std::move(range.error());
            error.reason = std::format("At {} Pa, {}", pressurePascals, error.reason);
            if (error.components.empty()) {
                error.components.push_back(law.component);
            }
            return std::unexpected(std::move(error));
        }
        if (!validRange(*range)) {
            return std::unexpected(
                ThermodynamicError{numericalFailure,
                                   std::format("Malformed temperature bounds or transitions at {} Pa", pressurePascals),
                                   {law.component}});
        }
        if (requestedTemperatureKelvin && (*requestedTemperatureKelvin < range->minimumTemperatureKelvin ||
                                           *requestedTemperatureKelvin > range->maximumTemperatureKelvin)) {
            return std::unexpected(ThermodynamicError{
                unsupportedState,
                std::format("{} K outside [{}, {}] K at {} Pa", *requestedTemperatureKelvin,
                            range->minimumTemperatureKelvin, range->maximumTemperatureKelvin, pressurePascals),
                {law.component}});
        }
        common.minimumTemperatureKelvin = std::max(common.minimumTemperatureKelvin, range->minimumTemperatureKelvin);
        common.maximumTemperatureKelvin = std::min(common.maximumTemperatureKelvin, range->maximumTemperatureKelvin);
        if (common.minimumTemperatureKelvin > common.maximumTemperatureKelvin) {
            return std::unexpected(
                ThermodynamicError{unsupportedState,
                                   std::format("No shared temperature interval at {} Pa", pressurePascals),
                                   {law.component}});
        }
        const auto& transitions = range->transitionTemperaturesKelvin;
        common.transitionTemperaturesKelvin.insert(common.transitionTemperaturesKelvin.end(), transitions.begin(),
                                                   transitions.end());
    }
    auto& boundaries = common.transitionTemperaturesKelvin;
    std::erase_if(boundaries, [&](double temperature) {
        return temperature <= common.minimumTemperatureKelvin || temperature >= common.maximumTemperatureKelvin;
    });
    std::ranges::sort(boundaries);
    boundaries.erase(std::unique(boundaries.begin(), boundaries.end()), boundaries.end());
    return common;
}
} // namespace derivean::simulation::thermodynamics::mixture
