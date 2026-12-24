#pragma once

#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::render::world {

inline void appendWrappedClipmapDirtyRectangles(std::vector<SurfaceClipmapDirtyRectangle>& output,
                                                std::uint32_t ringIndex, std::int64_t startGridX,
                                                std::int64_t startGridY, std::uint32_t widthTexels,
                                                std::uint32_t heightTexels) {
    if (widthTexels == 0U || heightTexels == 0U) {
        return;
    }
    const std::uint32_t clampedWidth = std::min(widthTexels, surfaceClipmapResolution);
    const std::uint32_t clampedHeight = std::min(heightTexels, surfaceClipmapResolution);
    const std::uint32_t firstX = static_cast<std::uint32_t>(startGridX) & surfaceClipmapResolutionMask;
    const std::uint32_t firstY = static_cast<std::uint32_t>(startGridY) & surfaceClipmapResolutionMask;

    const std::uint32_t firstWidth = std::min(clampedWidth, surfaceClipmapResolution - firstX);
    const std::uint32_t secondWidth = clampedWidth - firstWidth;
    const std::uint32_t firstHeight = std::min(clampedHeight, surfaceClipmapResolution - firstY);
    const std::uint32_t secondHeight = clampedHeight - firstHeight;

    output.push_back({ringIndex, firstX, firstY, firstWidth, firstHeight});
    if (secondWidth > 0U) {
        output.push_back({ringIndex, 0U, firstY, secondWidth, firstHeight});
    }
    if (secondHeight > 0U) {
        output.push_back({ringIndex, firstX, 0U, firstWidth, secondHeight});
        if (secondWidth > 0U) {
            output.push_back({ringIndex, 0U, 0U, secondWidth, secondHeight});
        }
    }
}

struct ClipmapGridRectangle {
    std::int64_t startX = 0;
    std::int64_t endX = 0;
    std::int64_t startY = 0;
    std::int64_t endY = 0;

    [[nodiscard]] bool empty() const noexcept {
        return endX <= startX || endY <= startY;
    }
};

[[nodiscard]] inline ClipmapGridRectangle intersectClipmapGridRectangles(const ClipmapGridRectangle& first,
                                                                         const ClipmapGridRectangle& second) noexcept {
    return ClipmapGridRectangle{
        .startX = std::max(first.startX, second.startX),
        .endX = std::min(first.endX, second.endX),
        .startY = std::max(first.startY, second.startY),
        .endY = std::min(first.endY, second.endY),
    };
}

template <typename EmitRectangle>
inline void forEachDisjointClipmapRectangleDifference(const ClipmapGridRectangle& minuend,
                                                      const ClipmapGridRectangle& subtrahend,
                                                      const EmitRectangle& emitRectangle) {
    if (minuend.empty()) {
        return;
    }
    const ClipmapGridRectangle overlap = intersectClipmapGridRectangles(minuend, subtrahend);
    if (overlap.empty()) {
        emitRectangle(minuend);
        return;
    }
    if (minuend.startY < overlap.startY) {
        emitRectangle(ClipmapGridRectangle{minuend.startX, minuend.endX, minuend.startY, overlap.startY});
    }
    if (overlap.endY < minuend.endY) {
        emitRectangle(ClipmapGridRectangle{minuend.startX, minuend.endX, overlap.endY, minuend.endY});
    }
    if (minuend.startX < overlap.startX) {
        emitRectangle(ClipmapGridRectangle{minuend.startX, overlap.startX, overlap.startY, overlap.endY});
    }
    if (overlap.endX < minuend.endX) {
        emitRectangle(ClipmapGridRectangle{overlap.endX, minuend.endX, overlap.startY, overlap.endY});
    }
}

[[nodiscard]] inline bool computeClipmapGridRangeForFlowFootprint(
    glm::dvec3 centerDirectionUnit, double halfExtentMeters, double cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, const SurfaceClipmapRingState& ring,
    double spacingMeters, std::int64_t& minimumGridXOut, std::int64_t& minimumGridYOut, std::uint32_t& widthOut,
    std::uint32_t& heightOut) noexcept {
    const double centerUpDot = glm::dot(centerDirectionUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const double centerEast = glm::dot(centerDirectionUnit, explorer.east) * scale;
    const double centerSouth = glm::dot(centerDirectionUnit, explorer.south) * scale;
    const double radiusMarginMeters = halfExtentMeters + 2.0 * std::max(cellSpacingMeters, spacingMeters);

    const std::int64_t ringEndX = ring.originGridX + static_cast<std::int64_t>(surfaceClipmapResolution);
    const std::int64_t ringEndY = ring.originGridY + static_cast<std::int64_t>(surfaceClipmapResolution);
    const std::int64_t rawStartX =
        static_cast<std::int64_t>(std::floor((centerEast - radiusMarginMeters) / spacingMeters));
    const std::int64_t rawEndX =
        static_cast<std::int64_t>(std::ceil((centerEast + radiusMarginMeters) / spacingMeters)) + 1;
    const std::int64_t rawStartY =
        static_cast<std::int64_t>(std::floor((centerSouth - radiusMarginMeters) / spacingMeters));
    const std::int64_t rawEndY =
        static_cast<std::int64_t>(std::ceil((centerSouth + radiusMarginMeters) / spacingMeters)) + 1;

    const std::int64_t clippedStartX = std::max(ring.originGridX, rawStartX);
    const std::int64_t clippedEndX = std::min(ringEndX, rawEndX);
    const std::int64_t clippedStartY = std::max(ring.originGridY, rawStartY);
    const std::int64_t clippedEndY = std::min(ringEndY, rawEndY);
    if (clippedEndX <= clippedStartX || clippedEndY <= clippedStartY) {
        return false;
    }
    minimumGridXOut = clippedStartX;
    minimumGridYOut = clippedStartY;
    widthOut = static_cast<std::uint32_t>(clippedEndX - clippedStartX);
    heightOut = static_cast<std::uint32_t>(clippedEndY - clippedStartY);
    return true;
}

[[nodiscard]] inline bool computeLocalFlowClipmapGridRange(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& activeFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, const SurfaceClipmapRingState& ring,
    double spacingMeters, std::int64_t& minimumGridXOut, std::int64_t& minimumGridYOut, std::uint32_t& widthOut,
    std::uint32_t& heightOut) noexcept {
    return computeClipmapGridRangeForFlowFootprint(
        activeFlow.centerDirectionUnit, activeFlow.halfExtentMeters, activeFlow.cellSpacingMeters, explorer,
        radiusMeters, ring, spacingMeters, minimumGridXOut, minimumGridYOut, widthOut, heightOut);
}

[[nodiscard]] inline ClipmapGridRectangle computeClippedFlowFootprintGridRectangle(
    glm::dvec3 centerDirectionUnit, double halfExtentMeters, double cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, const SurfaceClipmapRingState& ring,
    double spacingMeters, const ClipmapGridRectangle& clipBounds) noexcept {
    std::int64_t startX = 0;
    std::int64_t startY = 0;
    std::uint32_t width = 0U;
    std::uint32_t height = 0U;
    if (!computeClipmapGridRangeForFlowFootprint(centerDirectionUnit, halfExtentMeters, cellSpacingMeters, explorer,
                                                 radiusMeters, ring, spacingMeters, startX, startY, width, height)) {
        return {};
    }
    return intersectClipmapGridRectangles(ClipmapGridRectangle{startX, startX + static_cast<std::int64_t>(width),
                                                               startY, startY + static_cast<std::int64_t>(height)},
                                          clipBounds);
}

[[nodiscard]] inline SurfaceClipmapUniforms buildSurfaceClipmapUniforms(
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings) noexcept {
    SurfaceClipmapUniforms uniforms{};
    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        const auto& ring = rings[ringIndex];
        const double spacingMeters = surfaceClipmapTexelSpacingsMeters[ringIndex];
        const double fullExtentMeters = static_cast<double>(surfaceClipmapResolution) * spacingMeters;
        const double minimumValidEast = (static_cast<double>(ring.originGridX) + 1.0) * spacingMeters;
        const double minimumValidSouth = (static_cast<double>(ring.originGridY) + 1.0) * spacingMeters;
        const double maximumValidEast =
            (static_cast<double>(ring.originGridX + static_cast<std::int64_t>(surfaceClipmapResolution)) - 1.0) *
            spacingMeters;
        const double maximumValidSouth =
            (static_cast<double>(ring.originGridY + static_cast<std::int64_t>(surfaceClipmapResolution)) - 1.0) *
            spacingMeters;
        uniforms.ringValidBoundsMeters[ringIndex] = glm::vec4{
            static_cast<float>(minimumValidEast),
            static_cast<float>(minimumValidSouth),
            static_cast<float>(maximumValidEast),
            static_cast<float>(maximumValidSouth),
        };
        const float ringActivityCode = !ring.initialized ? 0.0f : (ring.hasEmission ? 2.0f : 1.0f);
        uniforms.ringMetrics[ringIndex] = glm::vec4{
            static_cast<float>(1.0 / fullExtentMeters),
            static_cast<float>(spacingMeters),
            static_cast<float>(ring.baseElevationMeters),
            ringActivityCode,
        };
    }
    return uniforms;
}

} // namespace derivean::render::world
