#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>

namespace derivean::render::world {
namespace {

[[nodiscard]] constexpr std::size_t wallRecord(std::uint32_t endpoint) noexcept {
    return (endpoint / 2U) * surfaceWallDrawWords;
}

// IEEE-754 binary32 monotone order mapping so coincident wall corners sort identically without rounding.
[[nodiscard]] std::uint32_t coordinateOrder(float meters) noexcept {
    static_assert(std::numeric_limits<float>::is_iec559);
    constexpr std::uint32_t midpoint = 1U << 31U;
    const auto magnitude = std::bit_cast<std::uint32_t>(std::abs(meters));
    return meters < 0.0f ? midpoint - magnitude : midpoint + magnitude;
}

[[nodiscard]] std::uint64_t cornerOrder(float eastMeters, float southMeters) noexcept {
    return (std::uint64_t{coordinateOrder(eastMeters)} << 32U) | coordinateOrder(southMeters);
}

void splitEndpoint(RegionalSurfaceGeometry& geometry, std::uint32_t endpoint, float elevation) {
    auto& walls = geometry.wallScratch;
    const auto record = wallRecord(endpoint);
    auto& metadata = walls[record + 2U];
    auto cornerIndex = std::bit_cast<std::uint32_t>(metadata.w);
    if (cornerIndex == 0U) {
        cornerIndex = static_cast<std::uint32_t>(geometry.drawWords.size());
        metadata.w = std::bit_cast<float>(cornerIndex);
        geometry.drawWords.emplace_back(metadata.x, metadata.x, metadata.y, metadata.y);
    }
    auto& corners = geometry.drawWords[cornerIndex];
    glm::vec4 triangle;
    if ((endpoint & 1U) == 0U) {
        triangle = {corners.x, metadata.x, elevation, metadata.x};
        corners.x = elevation;
    } else {
        triangle = {metadata.y, elevation, metadata.y, corners.w};
        corners.w = elevation;
    }
    const auto edge = walls[record];
    const auto stitch = walls[record + 1U];
    const auto material = walls[record + 3U];
    const auto triangleIndex = static_cast<std::uint32_t>(geometry.drawWords.size());
    const glm::vec4 extra{metadata.x, metadata.y, metadata.z, std::bit_cast<float>(triangleIndex)};
    geometry.drawWords.push_back(triangle);
    walls.insert(walls.end(), {edge, stitch, extra, material});
}

} // namespace

void splitRegionalSurfaceWalls(RegionalSurfaceGeometry& geometry) {
    const auto& walls = geometry.wallScratch;
    auto& endpoints = geometry.wallEndpointScratch;
    endpoints.clear();
    for (std::size_t index = 2U; index < walls.size(); index += surfaceWallDrawWords) {
        if (walls[index].y - walls[index].x > engine::surfaceExplorer::surfaceVoxelHeightMeters) {
            endpoints.resize(2U * (walls.size() / surfaceWallDrawWords));
            std::iota(endpoints.begin(), endpoints.end(), 0U);
            break;
        }
    }

    if (endpoints.empty()) {
        return;
    }

    std::vector<std::uint64_t> locations(endpoints.size());
    for (std::size_t wall = 0U; wall < walls.size() / surfaceWallDrawWords; ++wall) {
        const auto edge = walls[wall * surfaceWallDrawWords];
        locations[2U * wall] = cornerOrder(edge.x, edge.y);
        locations[2U * wall + 1U] = cornerOrder(edge.z, edge.w);
    }
    const auto location = [&](std::uint32_t endpoint) {
        return locations[endpoint];
    };
    std::ranges::sort(endpoints, std::ranges::less{}, location);

    std::vector<float> heights;
    for (auto first = endpoints.begin(); first != endpoints.end();) {
        const auto corner = location(*first);
        const auto initial = walls[wallRecord(*first) + 2U];
        bool sameHeights = true;
        auto last = first + 1;
        while (last != endpoints.end() && location(*last) == corner) {
            const auto metadata = walls[wallRecord(*last) + 2U];
            sameHeights &= metadata.x == initial.x && metadata.y == initial.y;
            ++last;
        }
        if (sameHeights) {
            first = last;
            continue;
        }
        heights.clear();
        for (auto current = first; current != last; ++current) {
            const auto metadata = walls[wallRecord(*current) + 2U];
            heights.push_back(metadata.x);
            heights.push_back(metadata.y);
        }
        std::ranges::sort(heights);
        const auto uniqueEnd = std::unique(heights.begin(), heights.end());
        for (; first != last; ++first) {
            const auto metadata = walls[wallRecord(*first) + 2U];
            auto lower = std::upper_bound(heights.begin(), uniqueEnd, metadata.x);
            auto upper = std::lower_bound(lower, uniqueEnd, metadata.y);
            while (lower != upper) {
                const float elevation = (*first & 1U) == 0U ? *lower++ : *--upper;
                splitEndpoint(geometry, *first, elevation);
            }
        }
    }
}

} // namespace derivean::render::world
