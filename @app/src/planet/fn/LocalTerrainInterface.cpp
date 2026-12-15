#include "planet/fn/LocalTerrainInterface.hpp"

#include "material-geometry/fn/Orientation.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <optional>

namespace derivean::application {
namespace {
using engine::terrainDetail::maximumSourcePoints;
using engine::voxelView::Ray;

// A convex S01 source has just one entry and exit. Identify the exterior triangle
// by its directed edges on the line, without rounding the crossing to a face.
bool containsCrossing(const engine::terrainDetail::Triangle& triangle, const Ray& ray, bool entering) {
    const auto& corners = triangle.cornersMeters;
    const world::DirectedSegment travel{world::Vector3Double{}, ray.direction};
    const int orientation = entering ? -1 : 1;
    bool nonzero = false;
    for (unsigned index = 0; index < corners.size(); ++index) {
        const int side = world::orientationSign({ray.originMeters, corners[index]},
                                                {ray.originMeters, corners[(index + 1) % 3]}, travel);
        if (side == -orientation) {
            return false;
        }
        nonzero = nonzero || side == orientation;
    }
    return nonzero;
}

std::optional<std::uint32_t> adjoiningPoint(const render::FlightTerrain& terrain, const Ray& ray,
                                            const world::SurfaceCrossing& first) {
    std::optional<std::uint32_t> neighbour;
    for (const auto& region : terrain.regions) {
        const auto& triangles = region->source->triangles;
        for (std::size_t index = 0; index < triangles.size(); ++index) {
            const auto& triangle = triangles[index];
            if (triangle.point != first.point || !containsCrossing(triangle, ray, first.entering)) {
                continue;
            }
            // Read the same pair as FlightInterface.slang. Conflicting triangles on an
            // exact edge cannot certify a unique coplanar neighbour for this ray.
            const auto pair = region->triangles[index].sourcePair;
            const auto adjacent = static_cast<std::uint32_t>(pair / maximumSourcePoints);
            if (adjacent == first.point || (neighbour && *neighbour != adjacent)) {
                return std::nullopt;
            }
            neighbour = adjacent;
        }
    }
    return neighbour;
}

// Read the sparse list used by SampleVoxel.slang directly from the submitted native
// atlas. Disconnected volumes and transferred textures have already lost their witness.
bool ownsPoint(const render::VoxelTerrain& terrain, std::uint32_t slot, std::uint32_t point) {
    const auto metadata = terrain.materialTexels.rbegin();
    const auto count = terrain.materialTexels.size();
    if (slot >= count) {
        return false;
    }
    const auto owner = metadata[slot];
    if (owner >= 0) {
        return owner == static_cast<float>(point + 1);
    }
    if (!(-owner >= 1 && -owner <= static_cast<float>(count))) {
        return false;
    }
    const auto start = static_cast<std::size_t>(-owner);
    const auto length = metadata[start - 1];
    if (!(length >= 1 && length <= maximumSourcePoints && length <= static_cast<float>(count - start))) {
        return false;
    }
    return std::binary_search(metadata + start, metadata + start + static_cast<std::size_t>(length),
                              static_cast<float>(point));
}
} // namespace

double flightInterfaceIncidence(const render::FlightTerrain& terrain, const Ray& ray,
                                const world::SurfaceCrossing& first) {
    // FlightBoundary.frag.slang offsets the first S01 plane along its unit normal.
    // On a shared edge take the tightest bound, as the reversed depth pass does.
    double incidence = 0;
    for (const auto& region : terrain.regions) {
        for (const auto& triangle : region->source->triangles) {
            if (triangle.point == first.point && containsCrossing(triangle, ray, first.entering)) {
                incidence = std::max(incidence, std::abs(world::computeDotProduct(triangle.outward, ray.direction)));
            }
        }
    }
    return incidence;
}

bool ownsFlightInterface(const render::FlightTerrain& terrain, const Ray& ray,
                         const engine::voxelCollision::CollisionContact& contact, const world::SurfaceCrossing& first) {
    if (!terrain.native) {
        return false;
    }
    // A native face stores an exact offset in eighths of a metre and the ordinal of its face bit.
    const auto& native = *terrain.native;
    const auto offset = [](std::int64_t coordinate, std::int64_t origin) {
        const auto cells = static_cast<std::uint64_t>(coordinate) - static_cast<std::uint64_t>(origin);
        return static_cast<float>(cells * engine::voxelGrid::VoxelEdgeMeters);
    };
    const auto voxel = contact.voxel;
    const std::array lower{offset(voxel.coordinateX, native.origin.coordinateX),
                           offset(voxel.coordinateY, native.origin.coordinateY),
                           offset(voxel.coordinateZ, native.origin.coordinateZ)};
    constexpr auto mask = (1U << render::VoxelFaceBits) - 1U;
    const auto face = static_cast<unsigned>(std::countr_zero(static_cast<unsigned>(contact.face)));
    const auto instance = std::ranges::find_if(native.faces, [&](const auto& candidate) {
        return candidate.lowerCornerMeters == lower && (candidate.faceAndMaterial & mask) == face;
    });
    if (instance == native.faces.end()) {
        return false;
    }
    const auto slot = instance->faceAndMaterial >> render::VoxelFaceBits;
    return ownsFlightInterface(terrain, native, slot, ray, first);
}

bool ownsFlightInterface(const render::FlightTerrain& terrain, const render::VoxelTerrain& geometry, std::uint32_t slot,
                         const engine::voxelView::Ray& ray, const world::SurfaceCrossing& first) {
    if (ownsPoint(geometry, slot, first.point)) {
        return true;
    }
    const auto adjacent = adjoiningPoint(terrain, ray, first);
    return adjacent && ownsPoint(geometry, slot, *adjacent);
}
} // namespace derivean::application
