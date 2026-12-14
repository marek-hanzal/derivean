#include "planet-run/service/MaterialColumn.hpp"
#include "spatial-thermal/fn/MaterialStateSource.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::engine::planetRun {
MaterialColumn::MaterialColumn(std::shared_ptr<const world::MaterialFields> fields, States states)
    : source(std::move(fields)), values(std::make_shared<const States>(std::move(states))) {
    const auto count = values->size();
    if (!source || count == 0 || count > std::numeric_limits<std::uint32_t>::max() || source->extents.size() != count ||
        source->internalEnergyJoules.size() != count || source->momentumKilogramMetersPerSecond.size() != count ||
        source->componentOffsets.size() != count + 1 || source->componentOffsets.front() != 0 ||
        source->componentOffsets.back() != source->components.size() ||
        !std::ranges::is_sorted(source->componentOffsets)) {
        throw std::invalid_argument("Incomplete S01 source for material states");
    }
    // A single S04 state describes a uniform thermal input. Momentum can vary within the support.
    if (simulation::thermal::hasThermodynamicFieldGradients(source->fieldGradients)) {
        throw std::invalid_argument("S04 material column requires uniform component and internal energy densities");
    }
    for (std::uint32_t point = 0; point < count; ++point) {
        if (auto verified = simulation::spatialThermal::validateThermalState(*source, point, values->at(point));
            !verified) {
            throw std::invalid_argument("S04 material does not match S01. " + verified.error());
        }
    }
}
} // namespace derivean::engine::planetRun
