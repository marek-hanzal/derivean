#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/PointOfInterestCluster.hpp"
#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-poi/schema/ProjectedPointOfInterest.hpp"
#include "planet-view/schema/View.hpp"

#include <span>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

inline constexpr double defaultPointOfInterestClusterRadiusPixels = 48.0;
inline constexpr double minimumOrbitalHemisphereDotProduct = 0.08;

[[nodiscard]] std::vector<ProjectedPointOfInterest> projectPointsOfInterest(const PlanetPointOfInterestCatalog& catalog,
                                                                            const PointOfInterestFilter& filter,
                                                                            const planetView::View& view,
                                                                            double viewportWidthPixels,
                                                                            double viewportHeightPixels);

[[nodiscard]] std::vector<PointOfInterestCluster> clusterProjectedPointsOfInterest(
    std::span<const ProjectedPointOfInterest> projectedPoints, const PlanetPointOfInterestCatalog& catalog,
    double clusterRadiusPixels = defaultPointOfInterestClusterRadiusPixels);

} // namespace derivean::engine::planetPointOfInterest
