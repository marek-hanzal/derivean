#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic-material/fn/TransitionPressure.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <compare>
#include <format>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicFailure;
using thermodynamics::ThermodynamicState;

const auto& componentLaws() {
    static const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    return laws;
}

PhaseProbe differentPhase(const MaterialRequest& request, double otherPressurePascals) {
    auto other = request;
    other.pressurePascals = otherPressurePascals;
    const auto probe = evaluateMaterialState(other);
    if (!probe) {
        return PhaseProbe::unavailable;
    }
    // A solid-to-solid transition leaves both liquid fractions zero. A changed set of boundaries also
    // warrants another start. Only the radial solver can establish two distinct equilibria.
    constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;
    // A caller can pass the original request, whose temperature may still be the reference.
    double temperatureKelvin = request.temperatureKelvin;
    if (request.specificEntropyJoulesPerKilogramKelvin) {
        const auto current = evaluateMaterialState(request);
        if (!current) {
            return PhaseProbe::unavailable;
        }
        temperatureKelvin = current->temperatureKelvin;
    }
    const auto sameSide = [&](double first, double second) {
        return (temperatureKelvin <=> first) == (probe->temperatureKelvin <=> second);
    };
    for (const auto& law : componentLaws()) {
        if (std::ranges::find(request.components, law.component, &world::ComponentMass::component) ==
            request.components.end()) {
            continue;
        }
        const auto first = law.temperatureRange(request.pressurePascals, occupied);
        const auto second = law.temperatureRange(otherPressurePascals, occupied);
        if (!first || !second) {
            return PhaseProbe::unavailable;
        }
        if (!std::ranges::equal(first->transitionTemperaturesKelvin, second->transitionTemperaturesKelvin, sameSide)) {
            return PhaseProbe::alternative;
        }
    }
    return PhaseProbe::unchanged;
}

MaterialRecoveryError pointFailure(std::size_t point, std::span<const world::ComponentMass> components,
                                   double volumeCubicMeters, double internalEnergyJoules, ThermodynamicError error) {
    auto inventory = std::format("Material point {} at {} m³ and {} J", point, volumeCubicMeters, internalEnergyJoules);
    for (const auto& component : components) {
        inventory += std::format(", component {} at {} kg", component.component, component.kilograms);
    }
    error.reason = std::format("{}. {}", inventory, error.reason);
    return {point, std::move(error)};
}
} // namespace

std::expected<ThermodynamicState, ThermodynamicError> evaluateMaterialState(const MaterialRequest& request) try {
    if (const auto entropy = request.specificEntropyJoulesPerKilogramKelvin) {
        if (request.constraints.internalEnergyJoules || !request.constraints.liquidMassFractions.empty()) {
            return std::unexpected(ThermodynamicError{ThermodynamicFailure::invalidInput,
                                                      "An isentrope cannot also prescribe energy or phase fractions"});
        }
        return thermodynamics::evaluateAtPressureAndEntropy(request.components, componentLaws(),
                                                            request.pressurePascals, *entropy);
    }
    // S04 applies any phase constraints to the entire shell, including its total internal energy in joules.
    return thermodynamics::evaluateAtPressureAndTemperature(
        request.components, componentLaws(), request.pressurePascals, request.temperatureKelvin, request.constraints,
        thermodynamics::EvaluationPurpose::occupiedVolume);
} catch (const std::bad_alloc&) {
    return std::unexpected(ThermodynamicError{ThermodynamicFailure::numericalFailure, "Material allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(ThermodynamicError{ThermodynamicFailure::numericalFailure, "Material storage exhausted"});
}

std::expected<MaterialResponse, ThermodynamicError> evaluateMaterial(const MaterialRequest& request) {
    auto state = evaluateMaterialState(request);
    if (!request.specificEntropyJoulesPerKilogramKelvin &&
        (request.constraints.internalEnergyJoules || !request.constraints.liquidMassFractions.empty()) &&
        (state || state.error().failure == ThermodynamicFailure::invalidInput ||
         state.error().failure == ThermodynamicFailure::unsupportedState)) {
        state = constrainTransition(request, componentLaws(), std::move(state));
    }
    if (!state) {
        return std::unexpected(std::move(state.error()));
    }
    const double massKilograms = world::componentMassKilograms(request.components);
    MaterialResponse response{state->volumeCubicMeters / massKilograms, state->internalEnergyJoules / massKilograms};
    if (!(response.specificVolumeCubicMetersPerKilogram > 0) ||
        !std::isfinite(response.specificVolumeCubicMetersPerKilogram) ||
        !std::isfinite(response.specificInternalEnergyJoulesPerKilogram)) {
        return std::unexpected(ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                                  "Unrepresentable shell volume in m³/kg or energy in J/kg"});
    }
    if (state->pressurePascals != request.pressurePascals) {
        response.pressurePascals = state->pressurePascals;
    }
    if (request.specificEntropyJoulesPerKilogramKelvin) {
        response.temperatureKelvin = state->temperatureKelvin;
    }
    response.differentPhase = differentPhase;
    return response;
}

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields) try {
    if (thermal::hasThermodynamicFieldGradients(fields.fieldGradients)) {
        return std::unexpected(MaterialRecoveryError{
            {},
            {ThermodynamicFailure::invalidInput,
             "Hydrostatic material recovery requires uniform component and internal energy densities"}});
    }
    const auto count = fields.extents.size();
    const auto& offsets = fields.componentOffsets;
    if (count == 0 || fields.internalEnergyJoules.size() != count || offsets.size() != count + 1 ||
        offsets.front() != 0 || offsets.back() != fields.components.size() || !std::ranges::is_sorted(offsets)) {
        return std::unexpected(MaterialRecoveryError{
            {}, {ThermodynamicFailure::invalidInput, "Empty or inconsistent occupied material columns"}});
    }
    std::vector<ThermodynamicState> states;
    states.reserve(count);
    for (std::size_t point = 0; point < count; ++point) {
        const auto components = world::pointComponents(fields, point);
        const double volumeCubicMeters = world::materialVolumeCubicMeters(fields.extents[point]);
        const double internalEnergyJoules = fields.internalEnergyJoules[point];
        auto state = thermodynamics::recoverFromVolumeAndEnergy(components, componentLaws(), volumeCubicMeters,
                                                                internalEnergyJoules);
        if (!state) {
            return std::unexpected(
                pointFailure(point, components, volumeCubicMeters, internalEnergyJoules, std::move(state.error())));
        }
        states.push_back(std::move(*state));
    }
    return states;
} catch (const std::bad_alloc&) {
    return std::unexpected(
        MaterialRecoveryError{{}, {ThermodynamicFailure::numericalFailure, "Material state allocation failed"}});
} catch (const std::length_error&) {
    return std::unexpected(
        MaterialRecoveryError{{}, {ThermodynamicFailure::numericalFailure, "Material states exceed storage capacity"}});
}
} // namespace derivean::simulation::hydrostatic
