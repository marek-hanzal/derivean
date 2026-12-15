#include "terrain-light/fn/LightSurfaces.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "terrain-boundary/fn/Exterior.hpp"
#include "terrain-detail/schema/Coverage.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render {
namespace {
using engine::terrainDetail::Region;
using engine::terrainDetail::Triangle;
using world::Vector3Double;

// A supporting plane cannot send light to the rest of the boundary, or intercept an entering
// ray from it. Test the positive half-space, using region bounds to skip whole sets of receivers.
bool facesBoundary(const Triangle& surface, const auto& regions) {
    const auto normal = surface.outward;
    const auto origin = surface.cornersMeters.front();
    const auto above = [&](Vector3Double vertex) {
        const auto displacement = world::subtractVectors(vertex, origin);
        return world::computeDotProduct(normal, displacement) >
               16 * std::numeric_limits<double>::epsilon() *
                   std::max({1., std::abs(displacement.coordinateX), std::abs(displacement.coordinateY),
                             std::abs(displacement.coordinateZ)});
    };
    return std::ranges::any_of(regions, [&](const auto& region) {
        Vector3Double farthest{};
        for (auto axis : world::coordinateAxes) {
            farthest.*axis = (normal.*axis >= 0 ? region->bounds.upperMeters : region->bounds.lowerMeters).*axis;
        }
        if (!above(farthest)) {
            return false;
        }
        return std::ranges::any_of(region->triangles, [&](const Triangle& triangle) {
            return std::ranges::any_of(triangle.cornersMeters, above);
        });
    });
}

std::expected<std::vector<LightSurface>, std::string> collect(
    const auto& regions, SurfaceMaterials& materials,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    std::vector<LightSurface> result;
    for (const auto& region : regions) {
        for (const auto& triangle : region->triangles) {
            if (!facesBoundary(triangle, regions)) {
                continue;
            }
            const auto material = surfaceMaterial(materials, triangle.point, states);
            if (!material) {
                return std::unexpected(material.error());
            }
            result.push_back({triangle, *material});
        }
    }
    return result;
}
} // namespace

std::expected<std::vector<LightSurface>, std::string> lightSurfaces(const engine::terrainDetail::Coverage& coverage,
                                                                    SurfaceMaterials& materials) {
    return collect(coverage.regions, materials, *coverage.source.material);
}

std::expected<std::vector<LightSurface>, std::string> lightSurfaces(
    std::span<const engine::voxelGrid::GeometryView> regions,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    const auto& matter = *regions.front()->matter;
    std::vector<bool> present(matter.fields->extents.size());
    for (const auto& region : regions) {
        for (const auto& volume : region->volumeContributions) {
            present.at(volume.point) = true;
        }
    }
    auto triangles = engine::terrainDetail::exterior(matter, present, {});
    if (!triangles) {
        return std::unexpected(triangles.error());
    }
    if (triangles->empty()) {
        return std::vector<LightSurface>{};
    }
    Region local{};
    local.triangles = std::move(*triangles);
    const auto first = local.triangles.front().cornersMeters.front();
    local.bounds = {first, first};
    for (const auto& triangle : local.triangles) {
        for (const auto corner : triangle.cornersMeters) {
            for (auto axis : world::coordinateAxes) {
                local.bounds.lowerMeters.*axis = std::min(local.bounds.lowerMeters.*axis, corner.*axis);
                local.bounds.upperMeters.*axis = std::max(local.bounds.upperMeters.*axis, corner.*axis);
            }
        }
    }
    SurfaceMaterials materials;
    return collect(std::array{&local}, materials, states);
}
} // namespace derivean::render
