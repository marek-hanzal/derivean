#pragma once
#include "flight-coverage/schema/CoverageTile.hpp"
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include <map>

namespace derivean::render::flightCoverage {
struct CoverageGrid {
    const FlightCoverageBudget& budget;
    FlightCoveragePlan& plan;
    std::size_t columns;
    std::size_t visitLimit;
    std::vector<int> excluded;
    // Per index, one current mask followed by one optional history mask.
    // After splitting, only disjoint pieces remain.
    std::multimap<std::size_t, CoverageTile> tiles;
};
} // namespace derivean::render::flightCoverage
