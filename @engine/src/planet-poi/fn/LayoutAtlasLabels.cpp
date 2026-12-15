#include "planet-poi/fn/LayoutAtlasLabels.hpp"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <string>
#include <vector>

namespace derivean::engine::planetPointOfInterest {
namespace {

[[nodiscard]] std::string toUppercaseAtlasText(std::string_view text) {
    std::string result;
    result.reserve(text.size());
    for (const char character : text) {
        result.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(character))));
    }
    return result;
}

[[nodiscard]] bool rectanglesOverlap(const PlacedAtlasLabel& first, double secondLeft, double secondTop,
                                     double secondWidth, double secondHeight, double paddingPixels) noexcept {
    return first.screenLeftPixels - paddingPixels < secondLeft + secondWidth &&
           first.screenLeftPixels + first.widthPixels + paddingPixels > secondLeft &&
           first.screenTopPixels - paddingPixels < secondTop + secondHeight &&
           first.screenTopPixels + first.heightPixels + paddingPixels > secondTop;
}

} // namespace

std::vector<PlacedAtlasLabel> layoutAtlasLabels(std::span<const ProjectedPointOfInterest> projectedPoints,
                                                const PlanetPointOfInterestCatalog& catalog, double viewportWidthPixels,
                                                double viewportHeightPixels, double leftClearancePixels,
                                                double leftClearanceBottomPixels) {
    std::vector<PlacedAtlasLabel> placedLabels;
    if (!(viewportWidthPixels > 64.0) || !(viewportHeightPixels > 64.0) || projectedPoints.empty()) {
        return placedLabels;
    }

    std::vector<std::size_t> candidateIndices;
    candidateIndices.reserve(projectedPoints.size());
    for (std::size_t index = 0U; index < projectedPoints.size(); ++index) {
        const std::size_t catalogIndex = projectedPoints[index].catalogIndex;
        if (catalogIndex < catalog.pointsOfInterest.size() && catalog.pointsOfInterest[catalogIndex].isNamedLandmark) {
            candidateIndices.push_back(index);
        }
    }

    std::ranges::sort(candidateIndices, [&](std::size_t leftIndex, std::size_t rightIndex) {
        const auto& left = catalog.pointsOfInterest[projectedPoints[leftIndex].catalogIndex];
        const auto& right = catalog.pointsOfInterest[projectedPoints[rightIndex].catalogIndex];
        if (left.prominenceScore != right.prominenceScore) {
            return left.prominenceScore > right.prominenceScore;
        }
        if (left.category != right.category) {
            return pointOfInterestCategoryPriority(left.category) < pointOfInterestCategoryPriority(right.category);
        }
        return left.columnIndex < right.columnIndex;
    });

    constexpr double horizontalMargin = 12.0;
    constexpr double topMargin = 42.0;
    constexpr double bottomMargin = 18.0;
    constexpr double labelHeight = 16.0;
    constexpr double verticalPinOffset = 15.0;
    constexpr double overlapPadding = 6.0;
    const double panelBottom = leftClearanceBottomPixels > 0.0 ? leftClearanceBottomPixels : viewportHeightPixels;

    for (const std::size_t projectedIndex : candidateIndices) {
        const auto& projected = projectedPoints[projectedIndex];
        const bool inPanelVerticalBand = leftClearancePixels > 0.0 && projected.screenVerticalPixels < panelBottom;
        const double minimumLeft = inPanelVerticalBand ? (leftClearancePixels + horizontalMargin) : horizontalMargin;
        if (projected.screenHorizontalPixels < minimumLeft ||
            projected.screenHorizontalPixels > (viewportWidthPixels - horizontalMargin)) {
            continue;
        }
        const auto& point = catalog.pointsOfInterest[projected.catalogIndex];
        const std::string displayText = toUppercaseAtlasText(point.title);
        const double estimatedWidth = static_cast<double>(displayText.size()) * 7.8 + 10.0;
        const double centeredLeft = projected.screenHorizontalPixels - 0.5 * estimatedWidth;
        const double candidateLeft = std::clamp(
            centeredLeft, minimumLeft, std::max(minimumLeft, viewportWidthPixels - estimatedWidth - horizontalMargin));
        if (std::abs(candidateLeft - centeredLeft) > 36.0 ||
            candidateLeft + estimatedWidth > viewportWidthPixels - horizontalMargin || candidateLeft < minimumLeft) {
            continue;
        }

        const double verticalCandidates[2] = {
            projected.screenVerticalPixels + verticalPinOffset,
            projected.screenVerticalPixels - verticalPinOffset - labelHeight,
        };
        for (const double candidateTop : verticalCandidates) {
            if (candidateTop < topMargin || (candidateTop + labelHeight) > (viewportHeightPixels - bottomMargin)) {
                continue;
            }
            if (leftClearancePixels > 0.0 && candidateLeft < (leftClearancePixels + horizontalMargin) &&
                candidateTop < panelBottom) {
                continue;
            }
            const bool overlapsPin = std::ranges::any_of(projectedPoints, [&](const ProjectedPointOfInterest& other) {
                if (other.catalogIndex == projected.catalogIndex) {
                    return false;
                }
                constexpr double pinHalfSize = 14.0;
                return (other.screenHorizontalPixels + pinHalfSize) > candidateLeft &&
                       (other.screenHorizontalPixels - pinHalfSize) < (candidateLeft + estimatedWidth) &&
                       (other.screenVerticalPixels + pinHalfSize) > candidateTop &&
                       (other.screenVerticalPixels - pinHalfSize) < (candidateTop + labelHeight);
            });
            if (overlapsPin) {
                continue;
            }
            const bool collides = std::ranges::any_of(placedLabels, [&](const PlacedAtlasLabel& existing) {
                return rectanglesOverlap(existing, candidateLeft, candidateTop, estimatedWidth, labelHeight,
                                         overlapPadding);
            });
            if (!collides) {
                placedLabels.push_back(PlacedAtlasLabel{
                    .catalogIndex = projected.catalogIndex,
                    .category = point.category,
                    .displayText = displayText,
                    .screenLeftPixels = candidateLeft,
                    .screenTopPixels = candidateTop,
                    .widthPixels = estimatedWidth,
                    .heightPixels = labelHeight,
                });
                break;
            }
        }
    }

    return placedLabels;
}

} // namespace derivean::engine::planetPointOfInterest
