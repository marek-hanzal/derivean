#include "spatial-thermal/fn/ReadThermalPoint.hpp"
#include "spatial-thermal/fn/MaterialStateSource.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <cmath>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::spatialThermal {
namespace {
std::expected<LocalThermalState, std::string> localState(const thermodynamics::ThermodynamicState& state) {
    LocalThermalState local{state.temperatureKelvin, state.pressurePascals, {}};
    local.liquidComponents.reserve(state.components.size());
    for (const auto& phase : state.components) {
        const double density = phase.liquidMassKilograms / state.volumeCubicMeters;
        if (!std::isfinite(density) || (density == 0 && phase.liquidMassKilograms != 0)) {
            return std::unexpected("local liquid density exceeds numeric range");
        }
        local.liquidComponents.push_back({phase.component, density});
    }
    return local;
}
} // namespace

std::expected<std::optional<LocalThermalState>, std::string> readThermalPoint(
    const world::PointReading& point, const MaterialStates& material,
    std::span<const thermodynamics::ComponentLaw> laws) {
    if (auto valid = validateMaterialSource(point.fields.get(), material); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (point.quality == world::QueryNumericalQuality::unresolved) {
        return std::unexpected(point.reason);
    }
    if (!point.material && !point.sample) {
        return std::nullopt;
    }
    if (!point.material || !point.sample || point.material->point >= material.states.size()) {
        return std::unexpected("thermal point query requires a resolved S09d point sample");
    }
    if (point.sample->densityKilogramsPerCubicMeter == 0) {
        return std::nullopt;
    }
    const auto owner = point.material->point;
    if (!hasThermalGradient(*material.fields, owner)) {
        const auto& state = material.states[owner];
        if (auto valid = validateThermalState(*material.fields, owner, state); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
        return localState(state);
    }

    // One cubic meter is a normalization of the local densities for S04's extensive inputs.
    std::vector<world::ComponentMass> components;
    components.reserve(point.sample->components.size());
    for (const auto& density : point.sample->components) {
        components.push_back({density.component, density.kilogramsPerCubicMeter});
    }
    const auto state = thermodynamics::recoverFromVolumeAndEnergy(components, laws, 1,
                                                                  point.sample->internalEnergyJoulesPerCubicMeter);
    if (!state) {
        const auto position = point.positionMeters;
        return std::unexpected(std::format("local S04 state at point {}, ({}, {}, {}) m: {}", owner,
                                           position.coordinateX, position.coordinateY, position.coordinateZ,
                                           state.error().reason));
    }
    return localState(*state);
}
} // namespace derivean::simulation::spatialThermal
