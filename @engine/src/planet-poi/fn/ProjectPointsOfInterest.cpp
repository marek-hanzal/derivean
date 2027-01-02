#include "planet-poi/fn/ProjectPointsOfInterest.hpp"

#include "planet-view/fn/ProjectPlanetMapMarker.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

std::vector<ProjectedPointOfInterest> projectPointsOfInterest(const PlanetPointOfInterestCatalog& catalog,
                                                              const PointOfInterestFilter& filter,
                                                              const planetView::View& view, double viewportWidthPixels,
                                                              double viewportHeightPixels) {
    std::vector<ProjectedPointOfInterest> projected;
    if (!(viewportWidthPixels > 0.0) || !(viewportHeightPixels > 0.0) || catalog.pointsOfInterest.empty()) {
        return projected;
    }

    const planetView::PlanetMapMarkerProjectionContext projectionContext =
        planetView::buildPlanetMapMarkerProjectionContext(view, viewportWidthPixels, viewportHeightPixels,
                                                          minimumOrbitalHemisphereDotProduct, 0.08);
    projected.reserve(catalog.pointsOfInterest.size());

    for (std::size_t index = 0U; index < catalog.pointsOfInterest.size(); ++index) {
        const auto& point = catalog.pointsOfInterest[index];
        if (!filter.isEnabled(point.category)) {
            continue;
        }
        const auto marker = planetView::projectPlanetMapMarkerWithContext(
            projectionContext, point.unitDirection, point.latitudeDegrees, point.longitudeDegrees);
        if (!marker.has_value()) {
            continue;
        }
        projected.push_back(ProjectedPointOfInterest{
            .catalogIndex = index,
            .category = point.category,
            .screenHorizontalPixels = marker->screenHorizontalPixels,
            .screenVerticalPixels = marker->screenVerticalPixels,
            .normalizedHorizontal = marker->normalizedHorizontal,
            .normalizedVertical = marker->normalizedVertical,
        });
    }
    return projected;
}

std::vector<PointOfInterestCluster> clusterProjectedPointsOfInterest(
    std::span<const ProjectedPointOfInterest> projectedPoints, const PlanetPointOfInterestCatalog& catalog,
    double clusterRadiusPixels) {
    std::vector<PointOfInterestCluster> clusters;
    if (projectedPoints.empty()) {
        return clusters;
    }

    const double effectiveRadius = std::max(clusterRadiusPixels, 0.0);
    std::vector<bool> assigned(projectedPoints.size(), false);
    clusters.reserve(projectedPoints.size());

    for (std::size_t seedIndex = 0U; seedIndex < projectedPoints.size(); ++seedIndex) {
        if (assigned[seedIndex]) {
            continue;
        }
        assigned[seedIndex] = true;
        const auto& seed = projectedPoints[seedIndex];

        PointOfInterestCluster cluster{};
        cluster.primaryCategory = seed.category;
        cluster.memberIndices.push_back(seed.catalogIndex);
        double sumHorizontal = seed.screenHorizontalPixels;
        double sumVertical = seed.screenVerticalPixels;

        for (std::size_t candidateIndex = seedIndex + 1U; candidateIndex < projectedPoints.size(); ++candidateIndex) {
            if (assigned[candidateIndex]) {
                continue;
            }
            const auto& candidate = projectedPoints[candidateIndex];
            const double distance = std::hypot(candidate.screenHorizontalPixels - seed.screenHorizontalPixels,
                                               candidate.screenVerticalPixels - seed.screenVerticalPixels);
            if (distance <= effectiveRadius) {
                assigned[candidateIndex] = true;
                cluster.memberIndices.push_back(candidate.catalogIndex);
                sumHorizontal += candidate.screenHorizontalPixels;
                sumVertical += candidate.screenVerticalPixels;
                if (pointOfInterestCategoryPriority(candidate.category) <
                    pointOfInterestCategoryPriority(cluster.primaryCategory)) {
                    cluster.primaryCategory = candidate.category;
                }
            }
        }

        std::ranges::sort(cluster.memberIndices, [&](std::size_t leftIndex, std::size_t rightIndex) {
            const auto& left = catalog.pointsOfInterest[leftIndex];
            const auto& right = catalog.pointsOfInterest[rightIndex];
            if (left.category != right.category) {
                return pointOfInterestCategoryPriority(left.category) < pointOfInterestCategoryPriority(right.category);
            }
            if (left.prominenceScore != right.prominenceScore) {
                return left.prominenceScore > right.prominenceScore;
            }
            return leftIndex < rightIndex;
        });

        const double memberCount = static_cast<double>(cluster.memberIndices.size());
        cluster.screenHorizontalPixels = sumHorizontal / memberCount;
        cluster.screenVerticalPixels = sumVertical / memberCount;
        constexpr stringIdentifier::StringIdentifier clusterIdentifierPrefix =
            stringIdentifier::makeCompileTimeStringIdentifier("cluster-");
        const stringIdentifier::StringIdentifier anchorIdentifier =
            catalog.pointsOfInterest[cluster.memberIndices.front()].stableIdentifier;
        cluster.stableIdentifier =
            cluster.memberIndices.size() > 1U
                ? stringIdentifier::combineStringIdentifiers(clusterIdentifierPrefix, anchorIdentifier)
                : anchorIdentifier;
        clusters.push_back(std::move(cluster));
    }

    return clusters;
}

} // namespace derivean::engine::planetPointOfInterest
