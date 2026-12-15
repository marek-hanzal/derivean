#include "planet-poi/fn/ProjectPointsOfInterest.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>
#include <string>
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

    const double aspectRatio = viewportWidthPixels / viewportHeightPixels;
    projected.reserve(catalog.pointsOfInterest.size());

    if (view.flatMap) {
        const auto clampedView = planetView::clampFlatMapView(view, aspectRatio);
        const glm::vec2 mapScale = camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio),
                                                                      static_cast<float>(clampedView.flatZoom));
        constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
        const double centerLongitudeDegrees = clampedView.flatCenterLongitudeRadians * degreesPerRadian;
        const double centerLatitudeDegrees = clampedView.flatCenterLatitudeRadians * degreesPerRadian;

        for (std::size_t index = 0U; index < catalog.pointsOfInterest.size(); ++index) {
            const auto& point = catalog.pointsOfInterest[index];
            if (!filter.isEnabled(point.category)) {
                continue;
            }
            const double deltaLongitudeDegrees = std::remainder(point.longitudeDegrees - centerLongitudeDegrees, 360.0);
            const double deltaLatitudeDegrees = point.latitudeDegrees - centerLatitudeDegrees;
            const double clipHorizontal = (deltaLongitudeDegrees / 180.0) * static_cast<double>(mapScale.x);
            const double clipVertical = (deltaLatitudeDegrees / 90.0) * static_cast<double>(mapScale.y);
            const double normalizedHorizontal = 0.5 * (clipHorizontal + 1.0);
            const double normalizedVertical = 0.5 * (1.0 - clipVertical);
            if (normalizedHorizontal < 0.0 || normalizedHorizontal > 1.0 || normalizedVertical < 0.0 ||
                normalizedVertical > 1.0) {
                continue;
            }
            projected.push_back(ProjectedPointOfInterest{
                .catalogIndex = index,
                .category = point.category,
                .screenHorizontalPixels = normalizedHorizontal * viewportWidthPixels,
                .screenVerticalPixels = normalizedVertical * viewportHeightPixels,
                .normalizedHorizontal = normalizedHorizontal,
                .normalizedVertical = normalizedVertical,
            });
        }
        return projected;
    }

    const camera::CameraState cameraState = planetView::toCameraState(view);
    const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
        cameraState.verticalFieldOfViewRadians, static_cast<float>(aspectRatio),
        camera::orbitalGlobeNearPlaneDistanceUnits, camera::orbitalGlobeFarPlaneDistanceUnits);
    const glm::mat4 viewProjectionMatrix = projectionMatrix * camera::computeCameraViewMatrix(cameraState);
    const camera::OrbitalBasis basis = camera::computeOrbitalBasis(cameraState.orbitalOrientation);
    const double perspectiveLimbDot =
        static_cast<double>(camera::orbitalGlobeRenderRadius / std::max(cameraState.orbitalDistanceUnits, 1.0e-4f));
    const double minimumVisibleDot = std::max(minimumOrbitalHemisphereDotProduct, perspectiveLimbDot + 0.08);

    for (std::size_t index = 0U; index < catalog.pointsOfInterest.size(); ++index) {
        const auto& point = catalog.pointsOfInterest[index];
        if (!filter.isEnabled(point.category)) {
            continue;
        }
        const double facingDot = point.unitDirection.coordinateX * basis.backDirection.x +
                                 point.unitDirection.coordinateY * basis.backDirection.y +
                                 point.unitDirection.coordinateZ * basis.backDirection.z;
        if (facingDot <= minimumVisibleDot) {
            continue;
        }
        const glm::vec3 worldPoint{
            static_cast<float>(point.unitDirection.coordinateX) * camera::orbitalGlobeRenderRadius,
            static_cast<float>(point.unitDirection.coordinateY) * camera::orbitalGlobeRenderRadius,
            static_cast<float>(point.unitDirection.coordinateZ) * camera::orbitalGlobeRenderRadius,
        };
        const glm::vec4 clip = viewProjectionMatrix * glm::vec4{worldPoint, 1.0f};
        if (!(clip.w > 1.0e-5f)) {
            continue;
        }
        const double normalizedHorizontal = 0.5 * (static_cast<double>(clip.x / clip.w) + 1.0);
        const double normalizedVertical = 0.5 * (1.0 - static_cast<double>(clip.y / clip.w));
        if (normalizedHorizontal < 0.0 || normalizedHorizontal > 1.0 || normalizedVertical < 0.0 ||
            normalizedVertical > 1.0) {
            continue;
        }
        projected.push_back(ProjectedPointOfInterest{
            .catalogIndex = index,
            .category = point.category,
            .screenHorizontalPixels = normalizedHorizontal * viewportWidthPixels,
            .screenVerticalPixels = normalizedVertical * viewportHeightPixels,
            .normalizedHorizontal = normalizedHorizontal,
            .normalizedVertical = normalizedVertical,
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
        const std::string& anchorIdentifier = catalog.pointsOfInterest[cluster.memberIndices.front()].stableIdentifier;
        cluster.stableIdentifier =
            cluster.memberIndices.size() > 1U ? ("cluster-" + anchorIdentifier) : anchorIdentifier;
        clusters.push_back(std::move(cluster));
    }

    return clusters;
}

} // namespace derivean::engine::planetPointOfInterest
