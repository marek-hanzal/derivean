#include "spatial-thermal/fn/MaterialStateSource.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::spatialThermal {
bool hasThermalGradient(const world::MaterialFields& fields, std::uint32_t point) {
    return std::ranges::any_of(world::pointFieldGradients(fields, point), [](const auto& gradient) {
        return gradient.quantity == world::MaterialFieldQuantity::componentMass ||
               gradient.quantity == world::MaterialFieldQuantity::internalEnergy;
    });
}

std::expected<void, std::string> validateMaterialSource(const world::MaterialFields* fields,
                                                        const MaterialStates& material) {
    if (!fields || material.fields.get() != fields || fields->extents.size() != material.states.size()) {
        return std::unexpected("thermal query requires the complete S04 column bound to the same committed S01 fields");
    }
    return {};
}

std::expected<void, std::string> validateThermalState(const world::MaterialFields& fields, std::uint32_t point,
                                                      const thermodynamics::ThermodynamicState& state) {
    const auto components = world::pointComponents(fields, point);
    const double volume = world::materialVolumeCubicMeters(fields.extents[point]);
    if (state.purpose != thermodynamics::EvaluationPurpose::occupiedVolume ||
        !(state.temperatureKelvin > 0 && std::isfinite(state.temperatureKelvin) && state.pressurePascals >= 0 &&
          std::isfinite(state.pressurePascals) && state.densityKilogramsPerCubicMeter > 0 &&
          std::isfinite(state.densityKilogramsPerCubicMeter)) ||
        state.volumeCubicMeters != volume || state.internalEnergyJoules != fields.internalEnergyJoules[point] ||
        state.densityKilogramsPerCubicMeter != world::componentMassKilograms(components) / volume) {
        return std::unexpected(
            std::format("occupied S04 state at point {} differs from its committed inventory", point));
    }
    auto phase = state.components.begin();
    for (const auto& component : components) {
        const double mass = component.kilograms;
        if (mass == 0) {
            continue;
        }
        constexpr double phaseBalanceTolerance = 2 * std::numeric_limits<double>::epsilon();
        if (phase == state.components.end() || phase->component != component.component ||
            !(phase->solidMassKilograms >= 0 && phase->liquidMassKilograms >= 0 && phase->liquidMassKilograms <= mass &&
              std::abs(phase->solidMassKilograms + phase->liquidMassKilograms - mass) <=
                  phaseBalanceTolerance * mass)) {
            return std::unexpected(std::format("S04 phase masses at point {} do not match {} kg of component {}", point,
                                               mass, component.component));
        }
        if (!std::isfinite(mass * phase->specificInternalEnergyJoulesPerKilogram)) {
            return std::unexpected(std::format("Nonfinite S04 energy at point {} for component {} at {} kg, {} J/kg",
                                               point, component.component, mass,
                                               phase->specificInternalEnergyJoulesPerKilogram));
        }
        ++phase;
    }
    if (phase != state.components.end()) {
        return std::unexpected(std::format("S04 has an extra phase inventory at point {}", point));
    }
    return {};
}
} // namespace derivean::simulation::spatialThermal
