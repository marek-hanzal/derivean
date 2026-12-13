#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <bit>
#include <glm/vec2.hpp>
#include <numeric>

namespace derivean::render::world {

namespace {

[[nodiscard]] constexpr std::size_t wallRecord(std::uint32_t endpoint) noexcept {
    return (endpoint / 2U) * surfaceWallDrawWords;
}

// Keep the diagonal from the bottom of the end to the top of the start. Each extra triangle
// fans from the opposite corner of that diagonal, leaving the other vertical edge unchanged.
void splitEndpoint(RegionalSurfaceGeometry& geometry, std::uint32_t endpoint, float elevation) {
    auto& walls = geometry.wallScratch;
    const auto record = wallRecord(endpoint);
    auto& metadata = walls[record + 2U];
    // The fourth word component carries an exact storage index. Zero selects the regular
    // rectangular wall, since the first buffer words always belong to roofs.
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
    const auto triangleIndex = static_cast<std::uint32_t>(geometry.drawWords.size());
    const glm::vec4 extra{metadata.x, metadata.y, metadata.z, std::bit_cast<float>(triangleIndex)};
    geometry.drawWords.push_back(triangle);
    walls.insert(walls.end(), {edge, stitch, extra});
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

    // Chart lattice coordinates are exact binary fractions at all stream levels. All segments
    // meeting at one coordinate must share the same vertical vertices after rasterizer rounding.
    const auto location = [&](std::uint32_t endpoint) {
        const auto edge = walls[wallRecord(endpoint)];
        return (endpoint & 1U) == 0U ? glm::vec2{edge.x, edge.y} : glm::vec2{edge.z, edge.w};
    };
    std::ranges::sort(
        endpoints,
        [](glm::vec2 first, glm::vec2 second) {
            return first.x < second.x || (first.x == second.x && first.y < second.y);
        },
        location);
    std::vector<float> heights;
    for (auto first = endpoints.begin(); first != endpoints.end();) {
        auto last = first;
        heights.clear();
        do {
            const auto metadata = walls[wallRecord(*last) + 2U];
            heights.push_back(metadata.x);
            heights.push_back(metadata.y);
            ++last;
        } while (last != endpoints.end() && location(*last) == location(*first));
        std::ranges::sort(heights);
        const auto uniqueEnd = std::unique(heights.begin(), heights.end());
        for (; first != last; ++first) {
            const auto metadata = walls[wallRecord(*first) + 2U];
            auto lower = std::upper_bound(heights.begin(), uniqueEnd, metadata.x);
            auto upper = std::lower_bound(lower, uniqueEnd, metadata.y);
            // Peel triangles toward the diagonal, bottom-up at the start and top-down at the end.
            while (lower != upper) {
                const float elevation = (*first & 1U) == 0U ? *lower++ : *--upper;
                splitEndpoint(geometry, *first, elevation);
            }
        }
    }
}

} // namespace derivean::render::world
