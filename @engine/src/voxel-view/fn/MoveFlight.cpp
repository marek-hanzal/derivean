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
    if (!turned) {
        return std::unexpected(turned.error());
    }
    const auto native = flightClearance::matchingFrame(snapshot, terrain);
    const auto [tangent, vertical] = camera::flightAxes(*turned, motion);
    const double horizontal = world::computeVectorLength(tangent);
    const auto radius = [center](const auto& flight) {
        return world::computeVectorLength(world::subtractVectors(flight.eyeMeters, center));
    };
    const auto destination = at(motion.elapsedSeconds);
    if (!destination) {
        // Only a supported descent reaching zero radius may still have an earlier obstruction.
        const auto scale = camera::flightMotionScaleMeters(turned->speedMetersPerSecond * motion.elapsedSeconds,
                                                           std::hypot(horizontal, vertical));
        if (!scale) {
            return std::unexpected(destination.error());
        }
        // Match the rounded rise used by camera::moveFlight at exactly zero radius.
        const double riseMeters = *scale * vertical;
        const double finalRadiusMeters = radius(*turned) + riseMeters;
        if (!std::isfinite(finalRadiusMeters) || finalRadiusMeters > 0) {
            return std::unexpected(destination.error());
        }
    }
    // Visit the actual S10b path in time order. Re-evaluating from the original pose keeps its exact endpoint.
    unsigned remaining = 128;
    const auto advance = [&](const auto& visit, double begin, const camera::FlightState& from, double end,
                             const auto& to) -> FlightStep {
        if (!remaining) {
            return {from, CollisionStatus::unavailable};
        }
        --remaining;
        const double travel = (end - begin) * turned->speedMetersPerSecond;
        // Steady radial and tangent speeds give |acceleration| = tangent speed * total speed / radius.
        // Linear interpolation error is at most max |acceleration| * duration² / 8 (voxel-collision.md).
        const double deviation = to ? horizontal * travel * travel / (8 * std::min(radius(from), radius(*to))) : 0;
        const auto status =
            to ? flightClearance::checkClearance(snapshot, native, from.eyeMeters, to->eyeMeters, deviation, false)
               : CollisionStatus::invalid;
        if (status == CollisionStatus::clear) {
            return {*to, status};
        }
        const double middle = std::midpoint(begin, end);
        if ((travel <= flightClearance::maximumStopTravelMeters &&
             deviation <= flightClearance::maximumStopChordErrorMeters) ||
            middle == begin || middle == end) {
            return {from, status};
        }
        const auto first = visit(visit, begin, from, middle, at(middle));
        if (first.status != CollisionStatus::clear) {
            return first;
        }
        return visit(visit, middle, first.flight, end, to);
    };
    const auto result = advance(advance, 0, *turned, motion.elapsedSeconds, destination);
    if (!destination && result.status == CollisionStatus::invalid) {
        return std::unexpected(destination.error());
    }
    return result;
}
} // namespace derivean::engine::voxelView
