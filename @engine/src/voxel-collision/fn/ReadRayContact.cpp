#include "voxel-collision/fn/ReadRayContact.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>

namespace derivean::engine::voxelCollision {

std::optional<CollisionContact> readRayContact(const CollisionFace& face, world::Vector3Double startMeters,
                                               world::Vector3Double directionMeters, double lengthMeters) {
    constexpr std::array coordinates{&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY,
                                     &world::Vector3Double::coordinateZ};
    const auto faceOrdinal = std::countr_zero(static_cast<unsigned>(face.face));
    const auto normal = coordinates[faceOrdinal / 2];
    const double normalDirection = directionMeters.*normal;
    if (normalDirection == 0.0) {
        return std::nullopt;
    }

    const double edgeMeters = voxelGrid::VoxelEdgeMeters;
    const auto corner = voxelGrid::voxelCornerMeters(face.voxel);
    const double planeMeters = faceOrdinal % 2 == 0 ? 0.0 : edgeMeters;
    const double fraction = (planeMeters - (startMeters.*normal - corner.*normal)) / normalDirection;
    if (fraction < 0.0 || fraction > 1.0) {
        return std::nullopt;
    }

    auto position = corner;
    position.*normal += planeMeters;
    for (const auto coordinate : coordinates) {
        if (coordinate == normal) {
            continue;
        }
        const double startOffset = startMeters.*coordinate - corner.*coordinate;
        const double faceOffset = std::fma(fraction, directionMeters.*coordinate, startOffset);
        // Allow binary64 roundoff in the division and evaluation at a shared edge.
        const double roundingMeters = 4 * std::numeric_limits<double>::epsilon() *
                                      (std::abs(startOffset) + std::abs(fraction * directionMeters.*coordinate));
        if (faceOffset < -roundingMeters || faceOffset > edgeMeters + roundingMeters) {
            return std::nullopt;
        }
        position.*coordinate += std::clamp(faceOffset, 0.0, edgeMeters);
    }
    return CollisionContact{face.voxel, face.face, position, lengthMeters * fraction, face.hasVerifiedSupport};
}

} // namespace derivean::engine::voxelCollision
