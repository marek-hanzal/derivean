#include "flight-clearance/fn/FlightClearance.hpp"
#include "flight-clearance/fn/MatterClearance.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"

namespace derivean::engine::flightClearance {
using voxelCollision::CollisionStatus;

const voxelStream::Frame* matchingFrame(const planetRun::Snapshot& snapshot,
                                        const terrainStream::TerrainFrame* terrain) {
    if (!terrain || terrain->snapshot.get() != &snapshot || !terrain->nativeFrame) {
        return nullptr;
    }
    const auto& native = *terrain->nativeFrame;
    return native.collision && native.source.matter == snapshot.sample->matter &&
                   native.source.revision == planetRun::describeRevision(snapshot) &&
                   native.source.revision == terrain->view.revision
               ? &native
               : nullptr;
}

CollisionStatus checkClearance(const planetRun::Snapshot& snapshot, const voxelStream::Frame* native,
                               world::Vector3Double start, world::Vector3Double end, double chordErrorMeters,
                               bool requireNative) {
    const double radius = eyeRadiusMeters + chordErrorMeters;
    const auto physical = matterClearance(*snapshot.sample->matter, start, end, radius);
    if (physical == CollisionStatus::hit || (!requireNative && physical == CollisionStatus::clear)) {
        return physical;
    }
    if (!native) {
        return CollisionStatus::unavailable;
    }
    // A mesh sweep cannot see the interior of a filled voxel when the entire probe starts inside it.
    const auto index = voxelGrid::voxelIndexAt(start);
    if (!index) {
        return CollisionStatus::invalid;
    }
    for (const auto& region : native->regions) {
        if (region.product && region.product->geometry && voxelGrid::findVoxel(*region.product->geometry, *index)) {
            return CollisionStatus::hit;
        }
    }
    // Use the existing discovery margin for local float coordinates and the Jolt mesh codec.
    const auto sweep = [&](world::Vector3Double from) {
        return native->collision
            ->castSphere(from, end, radius + 1. / 1024, voxelCollision::CollisionSurface::matterBoundary)
            .status;
    };
    const auto status = sweep(start);
    // Jolt checks initial overlap but can treat a short approach to a voxel edge as parallel.
    // Close the other end explicitly. See the 5 mm reproduction and bound in voxel-collision.md.
    if (status == CollisionStatus::clear && start != end) {
        return sweep(end);
    }
    return status == CollisionStatus::invalid ? CollisionStatus::unavailable : status;
}
} // namespace derivean::engine::flightClearance
