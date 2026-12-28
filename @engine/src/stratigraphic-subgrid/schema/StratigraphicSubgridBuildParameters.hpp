#pragma once

#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratigraphicSubgrid {

struct StratigraphicSubgridBuildParameters {
    double windowSpanMeters = 64'000.0;
    double cellSpacingMeters = defaultSubgridCellSpacingMeters;
    std::uint64_t worldSeed = defaultSubgridSeed;
    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::stratigraphicSubgrid
