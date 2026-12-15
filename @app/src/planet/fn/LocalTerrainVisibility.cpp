#include "planet/fn/LocalTerrainVisibility.hpp"

#include "planet/fn/LocalTerrainBounds.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::application {
namespace {
using engine::voxelView::Ray;

double outwardComponent(engine::voxelGrid::VoxelFace face, world::Vector3Double direction) {
    using engine::voxelGrid::VoxelFace;
    switch (face) {
    case VoxelFace::negativeX:
        return -direction.coordinateX;
    case VoxelFace::positiveX:
        return direction.coordinateX;
    case VoxelFace::negativeY:
        return -direction.coordinateY;
    case VoxelFace::positiveY:
        return direction.coordinateY;
    case VoxelFace::negativeZ:
        return -direction.coordinateZ;
    case VoxelFace::positiveZ:
        return direction.coordinateZ;
    }
    return 0;
}

float projectedDepth(const engine::camera::FlightView& view, double forward, double distance) {
    const double eyeDepth = view.nearMeters + std::max(0., distance) * forward;
    return static_cast<float>((view.nearMeters / eyeDepth) *
                              ((view.farMeters - eyeDepth) / (view.farMeters - view.nearMeters)));
}

bool visibleBoundary(const LocalTerrainFrame& frame, const Ray& ray, double distance, double outward,
                     std::span<const world::SurfaceCrossing> crossings, const auto& ownsBoundary) {
    if (crossings.empty() || crossings.front().distanceMeters > ray.maximumDistanceMeters) {
        return true;
    }
    // Use the same reversed D32 comparison as CompositeFlightVoxel.frag.slang. In particular,
    // a contact rounded just in front of the second surface still fails at equal stored depth.
    const auto& view = *frame.flight;
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    const auto depth = [&](double distanceMeters) {
        return projectedDepth(view, forward, distanceMeters);
    };
    const auto& first = crossings.front();
    // A lateral entry behind the only exit can be displaced into the ray even in open space.
    if (first.entering != (outward < 0)) {
        return false;
    }
    const auto opposite = std::ranges::find(crossings, !first.entering, &world::SurfaceCrossing::entering);
    const auto second = opposite == crossings.end() || opposite->distanceMeters > ray.maximumDistanceMeters
                            ? 0.f
                            : depth(opposite->distanceMeters);
    const auto candidate = depth(distance);
    if (candidate <= second) {
        return false;
    }
    // A ray within one diagonal already passes the plane bound at every angle.
    constexpr double diagonal = std::numbers::sqrt3 * engine::voxelGrid::VoxelEdgeMeters;
    if (candidate <= depth(first.distanceMeters + diagonal)) {
        const auto incidence = flightInterfaceIncidence(*frame.flightTerrain, ray, first);
        if (incidence > 0 && candidate <= depth(first.distanceMeters + diagonal / incidence)) {
            return false;
        }
    }
    // A native wall can precede a thin sheet by less than a diagonal even though
    // the sheet's exit lies farther away. Every crossing needs the published witness.
    return ownsBoundary(first);
}
} // namespace

bool visibleFlightWall(const LocalTerrainFrame& frame, const Ray& ray,
                       const engine::voxelCollision::CollisionContact& contact,
                       std::span<const world::SurfaceCrossing> crossings) {
    return visibleBoundary(frame, ray, contact.distanceMeters, outwardComponent(contact.face, ray.direction), crossings,
                           [&](const auto& first) {
                               return ownsFlightInterface(*frame.flightTerrain, ray, contact, first);
                           });
}

bool coveredByFlightPage(const LocalTerrainFrame& frame, const Ray& ray, double distance,
                         std::span<const world::SurfaceCrossing> crossings) {
    const auto& view = *frame.flight;
    const auto& terrain = *frame.flightTerrain;
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    const auto selected = projectedDepth(view, forward, distance);
    const std::array direction{ray.direction.coordinateX, ray.direction.coordinateY, ray.direction.coordinateZ};
    constexpr double edge = engine::voxelGrid::VoxelEdgeMeters;
    constexpr double width = edge * engine::terrainDetail::surfacePageEdgeVoxels;
    for (const auto& page : terrain.pages) {
        // Clip the whole page first. A D32 tie still matters because pages are drawn last.
        const auto minimum = engine::voxelGrid::voxelCornerMeters(page.origin);
        const auto maximum = world::addVectors(minimum, {width, width, width});
        double entry, exit;
        if (!intersectLocalTerrainBox(ray, minimum, maximum, 0, entry, exit) ||
            projectedDepth(view, forward, entry) < selected) {
            continue;
        }
        const auto relative = world::subtractVectors(ray.originMeters, minimum);
        const std::array origin{relative.coordinateX, relative.coordinateY, relative.coordinateZ};
        const auto& geometry = *page.appearance;
        for (std::size_t index = 0; index < render::faceCount(geometry); ++index) {
            const auto face = render::voxelFaceAt(geometry, index);
            const auto ordinal = face.faceAndMaterial & ((1U << render::VoxelFaceBits) - 1);
            const unsigned axis = ordinal / 2;
            if (axis >= 3 || direction[axis] == 0) {
                continue;
            }
            const bool positive = ordinal % 2;
            const auto& lower = face.lowerCornerMeters;
            const double plane = lower[axis] + (positive ? edge : 0);
            const double along = (plane - origin[axis]) / direction[axis];
            // The page is recorded after native faces with GREATER_OR_EQUAL, including tied D32 values.
            if (along < 0 || along > ray.maximumDistanceMeters || projectedDepth(view, forward, along) < selected) {
                continue;
            }
            const auto inside = [&](unsigned other) {
                const double coordinate = std::fma(direction[other], along, origin[other]);
                return coordinate >= lower[other] && coordinate <= lower[other] + edge;
            };
            const auto owns = [&](const auto& first) {
                const auto slot = face.faceAndMaterial >> render::VoxelFaceBits;
                return ownsFlightInterface(terrain, geometry, slot, ray, first);
            };
            if (inside((axis + 1) % 3) && inside((axis + 2) % 3) &&
                visibleBoundary(frame, ray, along, positive ? direction[axis] : -direction[axis], crossings, owns)) {
                return true;
            }
        }
    }
    return false;
}
} // namespace derivean::application
