#pragma once

#include "planet/type/ElevationHistogram.hpp"

#include <span>

namespace derivean::simulation::planet {

// Computes an area-weighted hypsometric elevation histogram and summary percentiles across cells.
ElevationHistogram computeAreaWeightedElevationHistogram(std::span<const double> cellElevationsMeters,
                                                         std::span<const double> cellAreasSquareMeters);

} // namespace derivean::simulation::planet
