#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>

namespace derivean::render::world {
namespace {

struct WallElevationRange {
    float lowerMeters = 0.0f;
    float upperMeters = 0.0f;
};

[[nodiscard]] constexpr std::size_t wallRecordOffset(std::uint32_t endpoint) noexcept {
    return static_cast<std::size_t>(endpoint / 2U) * surfaceWallDrawWords;
}

[[nodiscard]] std::uint32_t coordinateOrder(float meters) noexcept {
    static_assert(std::numeric_limits<float>::is_iec559);
    constexpr std::uint32_t midpoint = 1U << 31U;
    const auto magnitude = std::bit_cast<std::uint32_t>(std::abs(meters));
    return meters < 0.0f ? midpoint - magnitude : midpoint + magnitude;
}

void splitWallEndpointInPlace(std::vector<glm::vec4>& wallWords, std::uint32_t endpoint, WallElevationRange range,
                              float splitElevationMeters) {
    const std::size_t record = wallRecordOffset(endpoint);
    auto& corners = wallWords[record + 1U];
    glm::vec4 triangleCorners{};
    if ((endpoint & 1U) == 0U) {
        triangleCorners = {corners.x, range.lowerMeters, splitElevationMeters, range.lowerMeters};
        corners.x = splitElevationMeters;
    } else {
        triangleCorners = {range.upperMeters, splitElevationMeters, range.upperMeters, corners.w};
        corners.w = splitElevationMeters;
    }
    const glm::vec4 chartEdge = wallWords[record];
    const glm::vec4 attributes = wallWords[record + 2U];
    const glm::vec4 geomorphWord = wallWords[record + 3U];
    wallWords.push_back(chartEdge);
    wallWords.push_back(triangleCorners);
    wallWords.push_back(attributes);
    wallWords.push_back(geomorphWord);
}

} // namespace

std::uint64_t computeWallCornerOrderKey(float eastMeters, float southMeters) noexcept {
    return (std::uint64_t{coordinateOrder(eastMeters)} << 32U) | coordinateOrder(southMeters);
}

void splitChunkSurfaceWalls(std::vector<glm::vec4>& wallWords,
                            std::span<const WallExternalCornerElevation> externalElevations) {
    const std::size_t originalWallCount = wallWords.size() / surfaceWallDrawWords;
    if (originalWallCount == 0U) {
        return;
    }

    bool hasTallWall = false;
    for (std::size_t wallIndex = 0U; wallIndex < originalWallCount; ++wallIndex) {
        const glm::vec4& corners = wallWords[wallIndex * surfaceWallDrawWords + 1U];
        if (corners.x == corners.y && corners.z == corners.w &&
            corners.z - corners.x > engine::surfaceExplorer::surfaceVoxelHeightMeters) {
            hasTallWall = true;
            break;
        }
    }
    if (!hasTallWall) {
        return;
    }

    std::vector<WallElevationRange> originalRanges(originalWallCount);
    std::vector<std::uint64_t> locations(2U * originalWallCount);
    for (std::size_t wallIndex = 0U; wallIndex < originalWallCount; ++wallIndex) {
        const std::size_t record = wallIndex * surfaceWallDrawWords;
        const glm::vec4& edge = wallWords[record];
        const glm::vec4& corners = wallWords[record + 1U];
        originalRanges[wallIndex] = {corners.x, corners.z};
        locations[2U * wallIndex] = computeWallCornerOrderKey(edge.x, edge.y);
        locations[2U * wallIndex + 1U] = computeWallCornerOrderKey(edge.z, edge.w);
    }

    std::vector<std::uint32_t> endpoints;
    endpoints.reserve(2U * originalWallCount);
    for (std::size_t wallIndex = 0U; wallIndex < originalWallCount; ++wallIndex) {
        const glm::vec4& corners = wallWords[wallIndex * surfaceWallDrawWords + 1U];
        if (corners.x == corners.y && corners.z == corners.w) {
            endpoints.push_back(static_cast<std::uint32_t>(2U * wallIndex));
            endpoints.push_back(static_cast<std::uint32_t>(2U * wallIndex + 1U));
        }
    }
    const auto readLocation = [&](std::uint32_t endpoint) noexcept {
        return locations[endpoint];
    };
    std::ranges::sort(endpoints, std::ranges::less{}, readLocation);

    std::vector<WallExternalCornerElevation> sortedExternal(externalElevations.begin(), externalElevations.end());
    std::ranges::sort(sortedExternal, std::ranges::less{}, &WallExternalCornerElevation::cornerOrderKey);
    std::size_t externalCursor = 0U;

    std::vector<float> heights;
    heights.reserve(16U);
    for (auto first = endpoints.begin(); first != endpoints.end();) {
        const std::uint64_t corner = readLocation(*first);
        const WallElevationRange initial = originalRanges[*first / 2U];
        bool sameHeights = true;
        auto last = first + 1;
        while (last != endpoints.end() && readLocation(*last) == corner) {
            const WallElevationRange candidate = originalRanges[*last / 2U];
            sameHeights &= candidate.lowerMeters == initial.lowerMeters && candidate.upperMeters == initial.upperMeters;
            ++last;
        }

        while (externalCursor < sortedExternal.size() && sortedExternal[externalCursor].cornerOrderKey < corner) {
            ++externalCursor;
        }
        const std::size_t externalBegin = externalCursor;
        while (externalCursor < sortedExternal.size() && sortedExternal[externalCursor].cornerOrderKey == corner) {
            const float externalHeight = sortedExternal[externalCursor].elevationMeters;
            sameHeights &= externalHeight == initial.lowerMeters || externalHeight == initial.upperMeters;
            ++externalCursor;
        }

        if (sameHeights) {
            first = last;
            continue;
        }

        heights.clear();
        for (auto current = first; current != last; ++current) {
            const WallElevationRange range = originalRanges[*current / 2U];
            heights.push_back(range.lowerMeters);
            heights.push_back(range.upperMeters);
        }
        for (std::size_t index = externalBegin; index < externalCursor; ++index) {
            heights.push_back(sortedExternal[index].elevationMeters);
        }
        std::ranges::sort(heights);
        const auto uniqueEnd = std::unique(heights.begin(), heights.end());
        for (; first != last; ++first) {
            const WallElevationRange range = originalRanges[*first / 2U];
            auto lower = std::upper_bound(heights.begin(), uniqueEnd, range.lowerMeters);
            auto upper = std::lower_bound(lower, uniqueEnd, range.upperMeters);
            while (lower != upper) {
                const float elevation = (*first & 1U) == 0U ? *lower++ : *--upper;
                splitWallEndpointInPlace(wallWords, *first, range, elevation);
            }
        }
    }
}

void splitRegionalSurfaceWalls(RegionalSurfaceGeometry& geometry) {
    splitChunkSurfaceWalls(geometry.wallScratch);
}

} // namespace derivean::render::world
