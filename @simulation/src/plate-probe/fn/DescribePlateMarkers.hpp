#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

// Only centres in this cell at the committed endpoint. A newly connected
// contact has no opening position, even though its sampling index is known.
[[nodiscard]] inline nlohmann::json describePlateMarkers(const MantleFlow& flow, const world::WorldGrid& grid,
                                                         std::uint32_t cellIndex) {
    const std::size_t count = grid.totalCellCount;
    if (!flow.plateSurvey || !flow.openingFaults || !flow.faults || cellIndex >= count ||
        flow.openingFaults->markers.size() != count || flow.faults->markers.size() != count) {
        return nullptr;
    }
    const auto& offsets = flow.plateSurvey->markerOffsets;
    const auto& indices = flow.plateSurvey->markerIndices;
    if (offsets.size() != count + 1 || offsets.front() != 0 || offsets.back() != indices.size() ||
        indices.size() > count || offsets[cellIndex] > offsets[cellIndex + 1] ||
        offsets[cellIndex + 1] > indices.size()) {
        return nullptr;
    }
    auto markers = nlohmann::json::array();
    for (auto position = offsets[cellIndex]; position < offsets[cellIndex + 1]; ++position) {
        const auto index = indices[position];
        if (index >= count || (position > offsets[cellIndex] && indices[position - 1] >= index)) {
            return nullptr;
        }
        const auto& opening = flow.openingFaults->markers[index];
        const auto& current = flow.faults->markers[index];
        if (!(current.lengthMeters > 0.) || !std::isfinite(current.lengthMeters) ||
            world::locateSurfaceCell(grid, current.direction) != cellIndex || !std::isfinite(opening.lengthMeters) ||
            opening.lengthMeters < 0.) {
            return nullptr;
        }
        nlohmann::json openingDirection = nullptr;
        std::optional<std::uint32_t> openingCell;
        if (opening.lengthMeters > 0.) {
            openingCell = world::locateSurfaceCell(grid, opening.direction);
            if (*openingCell >= count) {
                return nullptr;
            }
            openingDirection = describeCoordinates(opening.direction);
        }
        markers.push_back({{"markerIndex", index},
                           {"openingCellIndex", openingCell},
                           {"openingDirectionUnit", std::move(openingDirection)},
                           {"cellIndex", cellIndex},
                           {"directionUnit", describeCoordinates(current.direction)}});
    }
    return markers;
}

} // namespace derivean::simulation::planet
