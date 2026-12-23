#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"

#include <cstdint>
#include <limits>

namespace derivean::simulation::columnHydrosphere {

// Single node in the spherical lower-star depression merge tree (Barnes, Callaghan & Wickert 2020).
// Elevation moments are anchored to minimumElevationMeters (sum a_i * (z_i - z_min) >= 0) to eliminate catastrophic
// cancellation on flat plateaus and trace water depths.
struct DepressionTreeNode {
    std::uint32_t parentNodeIndex = invalidDepressionNodeIndex;
    std::uint32_t firstChildOffset = 0U;
    std::uint32_t childCount = 0U;
    std::uint32_t spillCellIndex = invalidHydrologicCellIndex;
    std::uint32_t entryLeafNodeIndex = invalidDepressionNodeIndex;
    double minimumElevationMeters = 0.0;
    double spillElevationMeters = std::numeric_limits<double>::infinity();
    double spillCapacityEffectiveVolumeCubicMeters = std::numeric_limits<double>::infinity();
    double cumulativeAreaSquareMeters = 0.0;
    double cumulativeAreaTimesRelativeElevationCubicMeters = 0.0;
};

} // namespace derivean::simulation::columnHydrosphere
