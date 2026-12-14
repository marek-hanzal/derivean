#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"

namespace derivean::simulation::thermal {
std::expected<ThermodynamicView, std::string> readThermodynamics(
    const PointLaws& laws, const std::shared_ptr<const world::MaterialFields>& fields) {
    if (!fields) {
        return std::unexpected("no committed material fields for thermodynamics");
    }
    if (hasThermodynamicFieldGradients(fields->fieldGradients)) {
        return std::unexpected("S04 thermodynamics requires uniform component and internal energy densities");
    }
    PointStocks stocks;
    OccupiedVolumes volumes;
    stocks.value.reserve(fields->extents.size());
    volumes.value.reserve(fields->extents.size());
    for (std::size_t point = 0; point < fields->extents.size(); ++point) {
        const auto components = world::pointComponents(*fields, point);
        stocks.value.push_back({point,
                                {{components.begin(), components.end()},
                                 fields->internalEnergyJoules[point],
                                 fields->momentumKilogramMetersPerSecond[point]}});
        volumes.value.push_back(world::materialVolumeCubicMeters(fields->extents[point]));
    }
    auto [states, decision] = InitialNode::calculate(laws, volumes, stocks);
    if (!states.value) {
        return std::unexpected(std::move(decision.value.reason));
    }
    return std::make_shared<const ThermodynamicReading>(fields, std::move(states));
}

const thermodynamics::ThermodynamicState* stateAt(const ThermodynamicView& view,
                                                  const std::shared_ptr<const world::MaterialFields>& fields,
                                                  std::size_t point) {
    if (!view || !fields || view->fields != fields || hasThermodynamicFieldGradients(fields->fieldGradients) ||
        !view->states.value || point >= view->states.value->size()) {
        return nullptr;
    }
    return &view->states.value->at(point);
}
} // namespace derivean::simulation::thermal
