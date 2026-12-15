#include "camera/fn/FlightMotion.hpp"
#include "flight-clearance/fn/FlightClearance.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::engine::voxelView {
using voxelCollision::CollisionStatus;

std::expected<FlightStep, std::string> moveFlight(const camera::FlightState& state, const planetRun::Snapshot& snapshot,
                                                  const camera::FlightMotion& motion,
                                                  const terrainStream::TerrainFrame* terrain) {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields) {
        return std::unexpected("Flight needs confirmed matter.");
    }
    const auto center = snapshot.reference.centerOfMassMeters;
    const auto at = [&](double seconds) {
        auto partial = motion;
        partial.elapsedSeconds = seconds;
        return camera::moveFlight(state, center, partial);
    };
    const auto turned = at(0);
    const auto destination = at(motion.elapsedSeconds);
    if (!turned || !destination) {
        return std::unexpected(turned ? destination.error() : turned.error());
    }
    const auto native = flightClearance::matchingFrame(snapshot, terrain);
    const double horizontal = std::hypot(motion.right, motion.forward * std::cos(turned->pitchRadians));
    const auto radius = [center](const auto& flight) {
        return world::computeVectorLength(world::subtractVectors(flight.eyeMeters, center));
    };
    // Visit the actual S10b path in time order. Re-evaluating from the original pose keeps its exact endpoint.
    unsigned remaining = 128;
    const auto advance = [&](const auto& visit, double begin, const camera::FlightState& from, double end,
                             const camera::FlightState& to) -> FlightStep {
        if (!remaining) {
            return {from, CollisionStatus::unavailable};
        }
        --remaining;
        const double travel = (end - begin) * turned->speedMetersPerSecond;
        // Steady radial and tangent speeds give |acceleration| = tangent speed * total speed / radius.
        // Linear interpolation error is at most max |acceleration| * duration² / 8 (voxel-collision.md).
        const double deviation = horizontal * travel * travel / (8 * std::min(radius(from), radius(to)));
        const auto status =
            flightClearance::checkClearance(snapshot, native, from.eyeMeters, to.eyeMeters, deviation, false);
        if (status == CollisionStatus::clear) {
            return {to, status};
        }
        const double middle = std::midpoint(begin, end);
        if ((travel <= voxelGrid::VoxelEdgeMeters / 8 && deviation <= 1. / 1024) || middle == begin || middle == end) {
            return {from, status};
        }
        const auto intermediate = at(middle);
        if (!intermediate) {
            return {from, CollisionStatus::unavailable};
        }
        const auto first = visit(visit, begin, from, middle, *intermediate);
        if (first.status != CollisionStatus::clear) {
            return first;
        }
        return visit(visit, middle, *intermediate, end, to);
    };
    return advance(advance, 0, *turned, motion.elapsedSeconds, *destination);
}
} // namespace derivean::engine::voxelView
