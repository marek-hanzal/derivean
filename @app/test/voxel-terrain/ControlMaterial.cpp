#include "voxel-terrain/ControlMaterial.hpp"

#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

#include <format>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace material = simulation::thermodynamics;
using engine::test::voxelControl::ControlPoints;

const simulation::thermal::PointLaws& controlLaws() {
    static const simulation::thermal::PointLaws laws{{material::ironLaw(), material::forsteriteLaw()}};
    return laws;
}

void appendBox(ControlPoints& points, world::SpaceBox box, std::uint32_t component) {
    simulation::test::appendLayer(
        points, box.lowerMeters.coordinateX, box.upperMeters.coordinateX - box.lowerMeters.coordinateX,
        [&](double) {
            return box.lowerMeters.coordinateZ;
        },
        [&](double) {
            return box.upperMeters.coordinateZ;
        },
        [&](world::MaterialVolume extent) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateY =
                    corner.coordinateY == 0 ? box.lowerMeters.coordinateY : box.upperMeters.coordinateY;
            }
            return engine::test::voxelControl::uniformMatter(extent, component);
        });
}
} // namespace

ControlPoints assignMaterial(ControlPoints points, bool heatComponentB) {
    // Keep the S01 control geometry and composition ratios. S04 is recovered from a stationary
    // inventory with consistent mass, occupied volume and internal energy.
    for (auto& point : points) {
        const bool hot = heatComponentB && point.components.size() == 1 && point.components.front().component == 1;
        for (auto& component : point.components) {
            if (component.component > 1) {
                throw std::runtime_error("unknown S01 control component");
            }
            component.component = component.component == 0 ? material::ironComponent : material::forsteriteComponent;
        }
        const double pressurePascals = hot ? 10e9 : 1e9;
        const double temperatureKelvin = hot ? 2700.0 : 1200.0;
        const auto state = material::evaluateAtPressureAndTemperature(point.components, controlLaws().value,
                                                                      pressurePascals, temperatureKelvin);
        if (!state) {
            throw std::runtime_error(std::format("could not initialize control material at {} Pa and {} K: {}",
                                                 pressurePascals, temperatureKelvin, state.error().reason));
        }
        const double scale = world::materialVolumeCubicMeters(point.extent) / state->volumeCubicMeters;
        for (auto& component : point.components) {
            component.kilograms *= scale;
        }
        point.internalEnergyJoules = state->internalEnergyJoules * scale;
        point.momentumKilogramMetersPerSecond = {};
    }
    return points;
}

ControlMaterial readMaterial(world::MatterView matter) {
    auto readings = simulation::thermal::readThermodynamics(controlLaws(), matter->fields);
    if (!readings) {
        throw std::runtime_error(std::move(readings.error()));
    }
    engine::planetRun::MaterialColumn::States states;
    states.reserve(matter->fields->extents.size());
    for (std::size_t point = 0; point < matter->fields->extents.size(); ++point) {
        const auto* state = simulation::thermal::stateAt(*readings, matter->fields, point);
        if (!state) {
            throw std::runtime_error(std::format("could not read S04 control point {}", point));
        }
        states.push_back(*state);
    }
    auto column = std::make_shared<const engine::planetRun::MaterialColumn>(matter->fields, std::move(states));
    return {std::move(matter), std::move(column)};
}

ControlPoints coatedVoxel() {
    // The full solid shell leaves a B core occupying one eighth of one voxel without any exposed surface.
    constexpr double edge = 0.125;
    constexpr double lower = edge / 4;
    constexpr double upper = 3 * edge / 4;
    ControlPoints points;
    appendBox(points, {{lower, lower, lower}, {upper, upper, upper}}, 1);
    appendBox(points, {{0, 0, 0}, {edge, edge, lower}}, 0);
    appendBox(points, {{0, 0, upper}, {edge, edge, edge}}, 0);
    appendBox(points, {{0, 0, lower}, {edge, lower, upper}}, 0);
    appendBox(points, {{0, upper, lower}, {edge, edge, upper}}, 0);
    appendBox(points, {{0, lower, lower}, {lower, upper, upper}}, 0);
    appendBox(points, {{upper, lower, lower}, {edge, upper, upper}}, 0);
    return points;
}

} // namespace derivean::application::test::voxelTerrain
