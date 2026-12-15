#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "flight-clearance/fn/FlightClearance.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <limits>

namespace derivean::engine::voxelView {
namespace {
using voxelCollision::CollisionStatus;
using world::Vector3Double;

camera::FlightState aim(const camera::FlightState& previous, Vector3Double center, Vector3Double eye,
                        Vector3Double forward) {
    const auto outward = world::normalizeVector(world::subtractVectors(eye, center));
    auto right = world::computeCrossProduct(forward, outward);
    const double horizontal = world::computeVectorLength(right);
    if (horizontal <= 64 * std::numeric_limits<double>::epsilon()) {
        // The ray fixes no heading at the pitch limits. Keep the old axis if it is still usable.
        right = previous.right;
        if (std::abs(world::computeDotProduct(right, outward)) > 0.99) {
            right = previous.outward;
        }
    }
    right = world::normalizeVector(world::projectOntoTangentPlane(right, outward));
    return {eye, right, outward, std::atan2(world::computeDotProduct(forward, outward), horizontal),
            previous.speedMetersPerSecond};
}
} // namespace

std::expected<FlightTarget, std::string> findFlightTarget(const planetRun::Snapshot& snapshot, const Ray& ray,
                                                          const camera::FlightState& previous) {
    if (!snapshot.sample || !camera::validFlight(previous) || !std::isfinite(ray.maximumDistanceMeters) ||
        ray.maximumDistanceMeters <= 0) {
        return std::unexpected("Flight needs a valid camera, ray and confirmed planet.");
    }
    const auto reading = world::readSurfaceRay(snapshot.sample->matter, ray.originMeters, ray.direction);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    if (reading->crossings.empty() || reading->crossings.front().distanceMeters > ray.maximumDistanceMeters) {
        return std::unexpected("The selected ray misses the planet.");
    }
    const auto& first = reading->crossings.front();
    if (!first.entering || first.distanceMeters <= flightClearance::eyeRadiusMeters) {
        return std::unexpected("No free approach to this surface.");
    }
    // Same stand-off as flight entry, shortened inside a gap. Never back through an unseen layer.
    constexpr double standOffMeters = 1.5;
    const auto direction = world::normalizeVector(ray.direction);
    const auto eye = first.distanceMeters <= standOffMeters
                         ? ray.originMeters
                         : world::subtractVectors(first.positionMeters, world::scaleVector(direction, standOffMeters));
    const auto flight = aim(previous, snapshot.reference.centerOfMassMeters, eye, direction);
    if (!camera::validFlight(flight) ||
        flightClearance::checkClearance(snapshot, nullptr, eye, eye, 0, false) == CollisionStatus::hit) {
        return std::unexpected("There is no room for the camera on the visible side.");
    }
    return FlightTarget{flight, first, planetRun::describeRevision(snapshot)};
}

CollisionStatus checkFlightTarget(const planetRun::Snapshot& snapshot, const terrainStream::TerrainFrame& terrain,
                                  const FlightTarget& target) {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields || !target.crossing.entering) {
        return CollisionStatus::invalid;
    }
    const auto native = flightClearance::matchingFrame(snapshot, &terrain);
    if (!native || target.revision != terrain.view.revision || camera::flightState(terrain.view) != target.flight) {
        return CollisionStatus::unavailable;
    }
    const auto eye = target.flight.eyeMeters;
    const auto status = flightClearance::checkClearance(snapshot, native, eye, eye, 0, true);
    if (status != CollisionStatus::clear) {
        return status;
    }
    const auto ray = camera::cameraRay(terrain.view, 0.5, 0.5);
    if (!ray) {
        return CollisionStatus::invalid;
    }
    // The destination near plane and the new heading both round in planet coordinates. Check that the
    // actual new center still reaches the requested interface before any other physical layer.
    const auto visible = world::readSurfaceRay(snapshot.sample->matter, ray->originMeters, ray->direction);
    if (!visible) {
        return CollisionStatus::invalid;
    }
    const auto position = target.crossing.positionMeters;
    if (visible->crossings.empty() || !visible->crossings.front().entering ||
        visible->crossings.front().point != target.crossing.point ||
        world::computeVectorLength(world::subtractVectors(visible->crossings.front().positionMeters, position)) >
            0x1p-18) {
        return CollisionStatus::hit;
    }
    const auto& collision = *native->collision;
    if (!collision.coversSweep(eye, position, flightClearance::eyeRadiusMeters)) {
        return CollisionStatus::unavailable;
    }
    // A subvoxel interface may have no native face. Reject earlier occluders, leaving final layer
    // ownership and depth comparisons to the renderer's selection rule.
    const auto boundary = collision.castRay(eye, position);
    if (!boundary.contact) {
        return boundary.status;
    }
    const auto offset = world::subtractVectors(position, boundary.contact->positionMeters);
    return world::computeVectorLengthSquared(offset) <= 3 * voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters
               ? CollisionStatus::clear
               : CollisionStatus::hit;
}
} // namespace derivean::engine::voxelView
