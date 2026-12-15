#include "flight-coverage/fn/ClassifySupport.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-detail/schema/Region.hpp"
#include <algorithm>
#include <limits>
#include <map>
#include <numeric>

namespace derivean::render::flightCoverage {
namespace {
// A thin side of a broad plate can miss pixel centres without losing the plate.
// Test the support of the *connected projected surface* along the normals of its
// largest triangle, and along both raster axes. A pixel square projects to
// |normalX| + |normalY| along that direction. This is a sufficient priority
// test, not a visibility proof. It stays fixed as a strip crosses a pixel.
bool narrowSupport(std::span<ProjectedTriangle*> triangles) {
    const ProjectedTriangle* largest = nullptr;
    double maximumArea = 0;
    for (const auto* triangle : triangles) {
        if (triangle->crossesEye) {
            return false;
        }
        const double area = projectedDoubleArea(*triangle);
        if (area > maximumArea) {
            largest = triangle;
            maximumArea = area;
        }
    }
    if (!largest) {
        return false;
    }
    const auto narrow = [&](double normalX, double normalY) {
        const double width = std::abs(normalX) + std::abs(normalY);
        double lower = std::numeric_limits<double>::infinity(), upper = -lower;
        for (const auto* triangle : triangles) {
            for (std::size_t vertex = 0; vertex < 3; ++vertex) {
                const double position = normalX * triangle->horizontal[vertex] + normalY * triangle->vertical[vertex];
                lower = std::min(lower, position);
                upper = std::max(upper, position);
            }
            if (upper - lower > width) {
                return false;
            }
        }
        return width > 0;
    };
    if (narrow(1, 0) || narrow(0, 1)) {
        return true;
    }
    for (std::size_t vertex = 0; vertex < 3; ++vertex) {
        const auto next = (vertex + 1) % 3;
        if (narrow(largest->vertical[next] - largest->vertical[vertex],
                   largest->horizontal[vertex] - largest->horizontal[next])) {
            return true;
        }
    }
    return false;
}
} // namespace

void classifySupport(const FlightTerrain& terrain, std::span<const ProjectedRegion> regions,
                     std::span<ProjectedTriangle> triangles) {
    // Regions batch unrelated volumes. Join their visible patches only by S01 point or
    // exact *planet-space* corners. A touching vertex may coarsen priority. Never use
    // this grouping to cull or occlude, and never weld by rounded screen coordinates.
    std::vector<std::uint32_t> parent;
    const auto root = [&](std::uint32_t point) {
        while (parent[point] != point) {
            parent[point] = parent[parent[point]];
            point = parent[point];
        }
        return point;
    };
    std::map<std::array<double, 3>, std::uint32_t> corners;
    for (const auto& region : regions) {
        if (!region.count) {
            continue;
        }
        for (const auto& source : terrain.regions[region.index]->source->triangles) {
            if (source.point >= engine::terrainDetail::maximumSourcePoints) {
                return;
            }
            if (source.point >= parent.size()) {
                const auto first = parent.size();
                parent.resize(source.point + 1);
                std::iota(parent.begin() + first, parent.end(), first);
            }
            for (const auto& corner : source.cornersMeters) {
                const std::array key{corner.coordinateX, corner.coordinateY, corner.coordinateZ};
                const auto [prior, inserted] = corners.try_emplace(key, source.point);
                if (!inserted) {
                    const auto first = root(prior->second);
                    const auto last = root(source.point);
                    parent[std::max(first, last)] = std::min(first, last);
                }
            }
        }
    }
    std::map<std::uint32_t, std::vector<ProjectedTriangle*>> components;
    for (auto& triangle : triangles) {
        if (triangle.point >= parent.size()) {
            return;
        }
        components[root(triangle.point)].push_back(&triangle);
    }
    for (auto& [point, patches] : components) {
        if (narrowSupport(patches)) {
            for (auto* patch : patches) {
                patch->narrow = true;
            }
        }
    }
}
} // namespace derivean::render::flightCoverage
