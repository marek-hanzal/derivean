#include "globe-tiles/fn/SelectVisibleGlobeTiles.hpp"

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/fn/GlobeCubeProjection.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <numbers>
#include <queue>

namespace derivean::render::world {
namespace {

struct TileVisibilityEvaluation {
    bool visible = false;
    std::uint8_t targetLevelOfDetail = 0U;
    float centerProximityScore = 0.0f;
};

struct ExpandableGlobeTileCandidate {
    GlobeTileKey key{};
    std::uint8_t targetLevelOfDetail = 0U;
    float priorityScore = 0.0f;

    [[nodiscard]] bool operator<(const ExpandableGlobeTileCandidate& other) const noexcept {
        return priorityScore < other.priorityScore;
    }
};

[[nodiscard]] std::uint8_t computeTargetLevelOfDetailFromPixelAngle(double pixelAngleRadians) noexcept {
    const double safePixelAngle = std::max(pixelAngleRadians, 1.0e-8);
    const double requiredTilesPerFaceSide =
        (0.5 * std::numbers::pi) /
        (static_cast<double>(globeTileInnerTexelsPerSide) * safePixelAngle * globeTileScreenSpaceResolutionBias);
    if (!(requiredTilesPerFaceSide > 1.0)) {
        return 0U;
    }
    const double rawLevel = std::ceil(std::log2(requiredTilesPerFaceSide));
    const double clampedLevel = std::clamp(rawLevel, 0.0, static_cast<double>(globeTileMaximumLevelOfDetail));
    return static_cast<std::uint8_t>(clampedLevel);
}

[[nodiscard]] float computeTilePriorityScore(std::uint8_t levelOfDetail, float centerProximityScore) noexcept {
    // Coarser levels always sort ahead of finer levels so ancestors finish baking before descendants.
    const float coarseLevelPriority = static_cast<float>(globeTileMaximumLevelOfDetail + 1U - levelOfDetail) * 100.0f;
    return coarseLevelPriority + std::clamp(centerProximityScore, 0.0f, 50.0f);
}

[[nodiscard]] TileVisibilityEvaluation evaluatePerspectiveGlobeTileVisibility(
    const GlobeTileSelectionRequest& request, const GlobeTileBoundingCap& boundingCap) noexcept {
    const double cameraDistanceUnits = glm::length(request.cameraPositionUnits);
    const double globeRadiusUnits = std::max(request.globeRadiusUnits, 1.0e-5);
    if (!(cameraDistanceUnits > globeRadiusUnits * 0.5)) {
        return {};
    }
    const glm::dvec3 cameraUnitDirection = request.cameraPositionUnits / cameraDistanceUnits;
    const double centerDot = std::clamp(glm::dot(boundingCap.centerDirection, cameraUnitDirection), -1.0, 1.0);
    const double centerAngleRadians = std::acos(centerDot);
    const double horizonRatio = std::clamp(globeRadiusUnits / cameraDistanceUnits, 0.0, 1.0);
    const double horizonAngleRadians = std::acos(horizonRatio);
    if (centerAngleRadians > horizonAngleRadians + boundingCap.angularRadiusRadians) {
        return {};
    }

    const glm::dvec3 tileCenterUnits = boundingCap.centerDirection * globeRadiusUnits;
    const glm::dvec3 displacementUnits = tileCenterUnits - request.cameraPositionUnits;
    const double chordRadiusUnits =
        globeRadiusUnits * 2.0 * std::sin(0.5 * std::min(boundingCap.angularRadiusRadians, std::numbers::pi));
    const double forwardDistance = glm::dot(displacementUnits, request.cameraForwardDirection);
    const double rightOffset = glm::dot(displacementUnits, request.cameraRightDirection);
    const double upOffset = glm::dot(displacementUnits, request.cameraUpDirection);
    if (forwardDistance > chordRadiusUnits) {
        const double tangentVertical = std::max(request.tangentHalfFieldOfView, 1.0e-4);
        const double tangentHorizontal = std::max(request.viewportAspectRatio, 0.25) * tangentVertical;
        const double inverseVerticalHypotenuse = 1.0 / std::sqrt(1.0 + tangentVertical * tangentVertical);
        const double inverseHorizontalHypotenuse = 1.0 / std::sqrt(1.0 + tangentHorizontal * tangentHorizontal);
        const double horizontalPlaneDistance = std::abs(rightOffset) * inverseHorizontalHypotenuse -
                                               forwardDistance * (tangentHorizontal * inverseHorizontalHypotenuse);
        const double verticalPlaneDistance = std::abs(upOffset) * inverseVerticalHypotenuse -
                                             forwardDistance * (tangentVertical * inverseVerticalHypotenuse);
        if (horizontalPlaneDistance > chordRadiusUnits || verticalPlaneDistance > chordRadiusUnits) {
            return {};
        }
    }

    const double altitudeUnits = std::max(cameraDistanceUnits - globeRadiusUnits, 1.0e-5);
    double closestSurfaceDistanceUnits = altitudeUnits;
    if (centerAngleRadians > boundingCap.angularRadiusRadians) {
        const double closestAngleRadians = centerAngleRadians - boundingCap.angularRadiusRadians;
        const double distanceSquared = cameraDistanceUnits * cameraDistanceUnits + globeRadiusUnits * globeRadiusUnits -
                                       2.0 * cameraDistanceUnits * globeRadiusUnits * std::cos(closestAngleRadians);
        closestSurfaceDistanceUnits = std::sqrt(std::max(distanceSquared, altitudeUnits * altitudeUnits));
    }

    const double safeViewportHeight = static_cast<double>(std::max<std::uint32_t>(request.viewportHeightPixels, 1U));
    const double rayAnglePerPixelRadians =
        (2.0 * std::max(request.tangentHalfFieldOfView, 1.0e-4)) / safeViewportHeight;
    const double surfacePixelAngleRadians = (closestSurfaceDistanceUnits * rayAnglePerPixelRadians) / globeRadiusUnits;
    return TileVisibilityEvaluation{
        .visible = true,
        .targetLevelOfDetail = computeTargetLevelOfDetailFromPixelAngle(surfacePixelAngleRadians),
        .centerProximityScore = static_cast<float>(25.0 * (1.0 + centerDot)),
    };
}

[[nodiscard]] TileVisibilityEvaluation evaluateFlatMapTileVisibility(const GlobeTileSelectionRequest& request,
                                                                     const GlobeTileBoundingCap& boundingCap) noexcept {
    constexpr double halfPi = 0.5 * std::numbers::pi;
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double safeScaleX = std::max(request.flatMapClipScale.x, 1.0e-4);
    const double safeScaleY = std::max(request.flatMapClipScale.y, 1.0e-4);
    const double halfLongitudeSpanRadians = std::numbers::pi / safeScaleX;
    const double halfLatitudeSpanRadians = halfPi / safeScaleY;
    const double minimumLatitudeRadians =
        std::clamp(request.flatCenterLatitudeRadians - halfLatitudeSpanRadians, -halfPi, halfPi);
    const double maximumLatitudeRadians =
        std::clamp(request.flatCenterLatitudeRadians + halfLatitudeSpanRadians, -halfPi, halfPi);

    const double tileLatitudeRadians = std::asin(std::clamp(boundingCap.centerDirection.y, -1.0, 1.0));
    if (tileLatitudeRadians + boundingCap.angularRadiusRadians < minimumLatitudeRadians ||
        tileLatitudeRadians - boundingCap.angularRadiusRadians > maximumLatitudeRadians) {
        return {};
    }

    const bool spansNearPole =
        (std::abs(tileLatitudeRadians) + boundingCap.angularRadiusRadians >= halfPi - 0.03) ||
        (std::max(std::abs(minimumLatitudeRadians), std::abs(maximumLatitudeRadians)) >= halfPi - 0.03);
    if (!spansNearPole && halfLongitudeSpanRadians < std::numbers::pi - 1.0e-4) {
        const double tileLongitudeRadians = std::atan2(-boundingCap.centerDirection.z, boundingCap.centerDirection.x);
        const double wrappedLongitudeDelta =
            std::remainder(tileLongitudeRadians - request.flatCenterLongitudeRadians, twoPi);
        const double cosinePeakLatitude = std::max(
            std::cos(std::min(std::abs(tileLatitudeRadians) + boundingCap.angularRadiusRadians, halfPi - 0.01)), 0.04);
        const double capLongitudeHalfWidth =
            std::min(std::numbers::pi, boundingCap.angularRadiusRadians / cosinePeakLatitude);
        if (std::abs(wrappedLongitudeDelta) > halfLongitudeSpanRadians + capLongitudeHalfWidth) {
            return {};
        }
    }

    const double safeViewportHeight = static_cast<double>(std::max<std::uint32_t>(request.viewportHeightPixels, 1U));
    const double pixelAngleRadians = (2.0 * halfLatitudeSpanRadians) / safeViewportHeight;
    const double cosineCenterLatitude = std::cos(request.flatCenterLatitudeRadians);
    const glm::dvec3 mapCenterDirection{
        cosineCenterLatitude * std::cos(request.flatCenterLongitudeRadians),
        std::sin(request.flatCenterLatitudeRadians),
        -cosineCenterLatitude * std::sin(request.flatCenterLongitudeRadians),
    };
    const double centerDot = std::clamp(glm::dot(boundingCap.centerDirection, mapCenterDirection), -1.0, 1.0);
    return TileVisibilityEvaluation{
        .visible = true,
        .targetLevelOfDetail = computeTargetLevelOfDetailFromPixelAngle(pixelAngleRadians),
        .centerProximityScore = static_cast<float>(25.0 * (1.0 + centerDot)),
    };
}

[[nodiscard]] TileVisibilityEvaluation evaluateGlobeTileVisibility(const GlobeTileSelectionRequest& request,
                                                                   const GlobeTileKey& key) noexcept {
    const GlobeTileBoundingCap boundingCap = computeGlobeTileBoundingCap(key);
    return request.flatMapEnabled ? evaluateFlatMapTileVisibility(request, boundingCap)
                                  : evaluatePerspectiveGlobeTileVisibility(request, boundingCap);
}

} // namespace

std::vector<SelectedGlobeTile> selectVisibleGlobeTiles(const GlobeTileSelectionRequest& selectionRequest) {
    const std::uint32_t maximumDesiredTiles =
        std::max<std::uint32_t>(selectionRequest.maximumDesiredTiles, globeTileCubeFaceCount);
    std::vector<SelectedGlobeTile> selectedTiles;
    selectedTiles.reserve(maximumDesiredTiles);
    std::priority_queue<ExpandableGlobeTileCandidate> expansionQueue;

    // Pin all 6 level-0 root cube faces first so every direction always has a guaranteed hole-free fallback.
    for (std::uint8_t cubeFaceIndex = 0U; cubeFaceIndex < globeTileCubeFaceCount; ++cubeFaceIndex) {
        const GlobeTileKey rootKey{cubeFaceIndex, 0U, 0U, 0U};
        const TileVisibilityEvaluation evaluation = evaluateGlobeTileVisibility(selectionRequest, rootKey);
        const float rootPriority =
            computeTilePriorityScore(0U, evaluation.visible ? evaluation.centerProximityScore : 0.0f);
        selectedTiles.push_back(SelectedGlobeTile{rootKey, rootPriority});
        if (evaluation.visible && evaluation.targetLevelOfDetail > 0U) {
            expansionQueue.push(ExpandableGlobeTileCandidate{rootKey, evaluation.targetLevelOfDetail, rootPriority});
        }
    }

    while (!expansionQueue.empty() && selectedTiles.size() < maximumDesiredTiles) {
        const ExpandableGlobeTileCandidate parent = expansionQueue.top();
        expansionQueue.pop();
        const std::uint8_t childLevel = static_cast<std::uint8_t>(parent.key.levelOfDetail + 1U);
        if (childLevel > globeTileMaximumLevelOfDetail) {
            continue;
        }
        for (std::uint16_t rowOffset = 0U; rowOffset < 2U; ++rowOffset) {
            for (std::uint16_t columnOffset = 0U; columnOffset < 2U; ++columnOffset) {
                if (selectedTiles.size() >= maximumDesiredTiles) {
                    break;
                }
                const GlobeTileKey childKey{
                    .cubeFaceIndex = parent.key.cubeFaceIndex,
                    .levelOfDetail = childLevel,
                    .tileColumn = static_cast<std::uint16_t>((static_cast<std::uint32_t>(parent.key.tileColumn) << 1U) |
                                                             static_cast<std::uint32_t>(columnOffset)),
                    .tileRow = static_cast<std::uint16_t>((static_cast<std::uint32_t>(parent.key.tileRow) << 1U) |
                                                          static_cast<std::uint32_t>(rowOffset)),
                };
                const TileVisibilityEvaluation evaluation = evaluateGlobeTileVisibility(selectionRequest, childKey);
                if (!evaluation.visible) {
                    continue;
                }
                const float childPriority = computeTilePriorityScore(childLevel, evaluation.centerProximityScore);
                selectedTiles.push_back(SelectedGlobeTile{childKey, childPriority});
                if (childLevel < evaluation.targetLevelOfDetail && childLevel < globeTileMaximumLevelOfDetail) {
                    expansionQueue.push(
                        ExpandableGlobeTileCandidate{childKey, evaluation.targetLevelOfDetail, childPriority});
                }
            }
        }
    }

    std::stable_sort(selectedTiles.begin(), selectedTiles.end(),
                     [](const SelectedGlobeTile& first, const SelectedGlobeTile& second) noexcept {
                         return first.priorityScore > second.priorityScore;
                     });
    return selectedTiles;
}

} // namespace derivean::render::world
