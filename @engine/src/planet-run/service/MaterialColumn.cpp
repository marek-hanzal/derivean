#include "planet-run/service/MaterialColumn.hpp"
#include "matter/fn/MaterialFields.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::engine::planetRun {

MaterialColumn::MaterialColumn(std::shared_ptr<const world::MaterialFields> fields, States states)
    : source(std::move(fields)), values(std::make_shared<const States>(std::move(states))) {
    const std::size_t count = values->size();
    if (!source || count == 0U || count > std::numeric_limits<std::uint32_t>::max() ||
        world::cellCount(*source) != count || source->internalEnergyJoules.size() != count ||
        source->momentumKilogramMetersPerSecond.size() != count || source->componentOffsets.size() != count + 1U ||
        source->componentOffsets.front() != 0U || source->componentOffsets.back() != source->components.size() ||
        !std::ranges::is_sorted(source->componentOffsets)) {
        throw std::invalid_argument("Incomplete Voronoi material source for thermodynamic states");
    }
    for (std::size_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
        const auto& state = values->at(cellIndex);
        if (!std::isfinite(state.temperatureKelvin) || !(state.temperatureKelvin > 0.0) ||
            !std::isfinite(state.pressurePascals) || state.pressurePascals < 0.0 ||
            !std::isfinite(state.densityKilogramsPerCubicMeter) || !(state.densityKilogramsPerCubicMeter > 0.0)) {
            throw std::invalid_argument("Non-finite or unphysical thermodynamic state in cell " +
                                        std::to_string(cellIndex));
        }
    }
}

} // namespace derivean::engine::planetRun
