#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic-material/fn/MeltingPressure.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicFailure;
using thermodynamics::ThermodynamicState;

bool differentPhase(const MaterialRequest& request, double otherPressurePascals) {
    auto other = request;
    other.pressurePascals = otherPressurePascals;
    const auto first = evaluateMaterialState(request);
    const auto second = evaluateMaterialState(other);
    if (!first || !second || first->components.size() != second->components.size()) {
        return false;
    }
    // Both evaluations use the same positive masses in key order. Two partial melts need not be distinct branches.
    for (std::size_t index = 0; index < first->components.size(); ++index) {
        const auto& original = first->components[index];
        const auto& alternative = second->components[index];
        if ((original.solidMassKilograms == 0 && alternative.liquidMassKilograms == 0) ||
            (original.liquidMassKilograms == 0 && alternative.solidMassKilograms == 0)) {
            return true;
        }
    }
    return false;
}

const auto& componentLaws() {
    static const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    return laws;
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
    if (!state && state.error().failure == ThermodynamicFailure::invalidInput) {
        if (const auto pressure = meltingPressurePascals(request)) {
            auto constrained = request;
            constrained.pressurePascals = *pressure;
            state = evaluateMaterialState(constrained);
        }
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
    response.differentPhase = differentPhase;
    return response;
}

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields) try {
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
