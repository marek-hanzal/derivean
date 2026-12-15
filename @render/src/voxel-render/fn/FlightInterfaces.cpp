#include "voxel-render/fn/FlightInterfaces.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-detail/schema/Coverage.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <tuple>

namespace derivean::render {
namespace {
using engine::terrainDetail::Triangle;
using world::Vector3Double;

constexpr unsigned sourceBits = 14;
static_assert(engine::terrainDetail::maximumSourcePoints == (1U << sourceBits));
constexpr std::uint32_t ambiguous = 1U << (2 * sourceBits);

struct Edge {
    const Triangle* triangle;
    std::uint32_t* pair;
    unsigned start;
};

auto coordinates(const Vector3Double& corner) {
    return std::tie(corner.coordinateX, corner.coordinateY, corner.coordinateZ);
}

const Vector3Double& corner(const Edge& edge, unsigned offset) {
    return edge.triangle->cornersMeters[(edge.start + offset) % 3];
}

auto key(const Edge& edge) {
    auto first = coordinates(corner(edge, 0));
    auto last = coordinates(corner(edge, 1));
    return first < last ? std::pair{first, last} : std::pair{last, first};
}

void acceptNeighbour(const Edge& edge, std::uint32_t neighbour) {
    const auto own = edge.triangle->point;
    const auto pair = own | (neighbour << sourceBits);
    if (*edge.pair == (own | (own << sourceBits)) || *edge.pair == pair) {
        *edge.pair = pair;
    } else {
        *edge.pair = ambiguous | own;
    }
}

void join(const Edge& first, const Edge& second) {
    if (first.triangle->point == second.triangle->point || corner(first, 0) != corner(second, 1) ||
        corner(first, 1) != corner(second, 0) ||
        world::computeDotProduct(first.triangle->outward, second.triangle->outward) <= 0) {
        return;
    }
    const auto origin = corner(first, 0);
    if (world::orientationSign({origin, corner(first, 1)}, {origin, corner(first, 2)}, {origin, corner(second, 2)}) ==
        0) {
        acceptNeighbour(first, second.triangle->point);
        acceptNeighbour(second, first.triangle->point);
    }
}
} // namespace

std::expected<std::shared_ptr<const FlightInterfaces>, std::string> prepareFlightInterfaces(
    const engine::terrainDetail::Coverage& coverage, const std::shared_ptr<const FlightInterfaces>& previous) {
    if (previous && std::ranges::equal(previous->regions, coverage.regions, [](const auto& past, const auto& current) {
            return current && past.lock() == current;
        })) {
        return previous;
    }
    auto result = std::make_shared<FlightInterfaces>();
    std::vector<Edge> edges;
    if (coverage.triangleCount > engine::terrainDetail::maximumBoundaryTriangles) {
        return std::unexpected("Excessive flight interface count");
    }
    edges.reserve(3 * coverage.triangleCount);
    result->regions.reserve(coverage.regions.size());
    result->sources.reserve(coverage.regions.size());
    for (const auto& region : coverage.regions) {
        if (!region || region->triangles.size() > engine::terrainDetail::maximumBoundaryTriangles - edges.size() / 3) {
            return std::unexpected("Invalid flight exterior region");
        }
        result->regions.push_back(region);
        auto& sources = result->sources.emplace_back();
        sources.reserve(region->triangles.size());
        for (const auto& triangle : region->triangles) {
            if (triangle.point >= engine::terrainDetail::maximumSourcePoints ||
                !std::ranges::all_of(triangle.cornersMeters, [](Vector3Double point) {
                    return std::isfinite(point.coordinateX) && std::isfinite(point.coordinateY) &&
                           std::isfinite(point.coordinateZ);
                })) {
                return std::unexpected("Invalid flight interface geometry");
            }
            auto& source = sources.emplace_back(triangle.point | (triangle.point << sourceBits));
            for (unsigned index = 0; index < 3; ++index) {
                edges.push_back({&triangle, &source, index});
            }
        }
    }
    // Require one exact shared exterior edge. A vertex, a distant part of the same
    // body, a non-manifold junction or an approximately parallel plane is insufficient.
    std::ranges::sort(edges, {}, key);
    for (std::size_t start = 0; start < edges.size();) {
        auto end = start + 1;
        while (end < edges.size() && key(edges[start]) == key(edges[end])) {
            ++end;
        }
        if (end == start + 2) {
            join(edges[start], edges[start + 1]);
        }
        start = end;
    }
    for (auto& region : result->sources) {
        for (auto& source : region) {
            if (source & ambiguous) {
                const auto own = source ^ ambiguous;
                source = own | (own << sourceBits);
            }
        }
    }
    return result;
}
} // namespace derivean::render
