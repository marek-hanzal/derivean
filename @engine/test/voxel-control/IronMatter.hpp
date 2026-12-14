#pragma once

#include "ControlMatter.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

namespace derivean::engine::test::voxelControl {
namespace thermal = simulation::thermodynamics;

inline thermal::ThermodynamicState checkedThermal(
    std::expected<thermal::ThermodynamicState, thermal::ThermodynamicError> result) {
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    return std::move(*result);
}

inline void assignIron(ControlPoints& points, double temperatureKelvin) {
    const std::array laws{thermal::ironLaw()};
    const std::array kilogram{world::ComponentMass{thermal::ironComponent, 1}};
    const auto state =
        checkedThermal(thermal::evaluateAtPressureAndTemperature(kilogram, laws, 10e9, temperatureKelvin));
    for (auto& point : points) {
        const double mass = world::materialVolumeCubicMeters(point.extent) / state.volumeCubicMeters;
        point.components = {{thermal::ironComponent, mass}};
        point.internalEnergyJoules = state.internalEnergyJoules * mass;
        point.momentumKilogramMetersPerSecond = {};
    }
}

inline thermal::ThermodynamicState recoverIron(const world::MaterialFields& fields, std::uint32_t point) {
    const std::array laws{thermal::ironLaw()};
    return checkedThermal(thermal::recoverFromVolumeAndEnergy(
        world::pointComponents(fields, point), laws, world::materialVolumeCubicMeters(fields.extents.at(point)),
        fields.internalEnergyJoules.at(point)));
}

inline std::shared_ptr<const planetRun::MaterialColumn> ironColumn(const world::MatterView& matter) {
    planetRun::MaterialColumn::States states;
    for (std::uint32_t point = 0; point < matter->fields->extents.size(); ++point) {
        states.push_back(recoverIron(*matter->fields, point));
    }
    return std::make_shared<const planetRun::MaterialColumn>(matter->fields, std::move(states));
}
} // namespace derivean::engine::test::voxelControl
