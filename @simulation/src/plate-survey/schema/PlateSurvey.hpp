#pragma once

#include "plate-survey/schema/PlateColumn.hpp"
#include "plate-survey/schema/PlateInterface.hpp"
#include "plate-survey/schema/PlateLayerMotion.hpp"

#include <vector>

namespace derivean::simulation::planet {

// Read-only measurements of a published interval. Region labels are
// recomputed after admission and play no role in the next force balance.
struct PlateSurvey {
    // Connected markers in their final cells, in original index order per cell.
    std::vector<std::uint32_t> markerOffsets;
    std::vector<std::uint32_t> markerIndices;
    std::vector<PlateColumn> columns;
    std::vector<PlateInterface> interfaces;
    std::vector<PlateLayerMotion> layers; // Layer-major like MantleFlow, deep to shallow.

    bool operator==(const PlateSurvey&) const = default;
};

} // namespace derivean::simulation::planet
