#pragma once

#include "planet-poi/schema/PlacedAtlasLabel.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/ProjectedPointOfInterest.hpp"

#include <span>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

[[nodiscard]] std::vector<PlacedAtlasLabel> layoutAtlasLabels(std::span<const ProjectedPointOfInterest> projectedPoints,
                                                              const PlanetPointOfInterestCatalog& catalog,
                                                              double viewportWidthPixels, double viewportHeightPixels,
                                                              double leftClearancePixels = 0.0,
                                                              double leftClearanceBottomPixels = 0.0);

} // namespace derivean::engine::planetPointOfInterest
