#include "camera/fn/FlightMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <algorithm>
#include <limits>
#include <numbers>

namespace derivean::engine::camera {
namespace {
constexpr double quarterTurn = std::numbers::pi / 2;
// At 2^30 m a binary64 spacing is 2^-22 m, below 1/256 pixel one voxel away at 2160 rows.
constexpr double maximumCoordinateMeters = 0x1p30;
constexpr double basisTolerance = 64 * std::numeric_limits<double>::epsilon();

bool validMotion(const FlightMotion& motion) {
    return std::isfinite(motion.turnRightRadians) && std::isfinite(motion.lookUpRadians) &&
           std::isfinite(motion.speedDoublings) && std::abs(motion.forward) <= 1 && std::abs(motion.right) <= 1 &&
           std::abs(motion.outward) <= 1 && std::isfinite(motion.elapsedSeconds) && motion.elapsedSeconds >= 0;
}

double horizontalFraction(double pitchRadians) {
    return std::abs(pitchRadians) == quarterTurn ? 0 : std::cos(pitchRadians);
}

world::Vector3Double heading(const FlightState& state) {
    return world::computeCrossProduct(state.outward, state.right);
}

world::Vector3Double sightVertical(const FlightState& state) {
    if (!state.horizon) {
        return state.outward;
    }
    const auto& horizon = *state.horizon;
    const double distance = world::computeVectorLength(world::subtractVectors(state.eyeMeters, horizon.siteMeters));
    const double fraction = distance / horizon.rangeMeters;
    if (fraction >= 1 || world::computeDotProduct(state.outward, horizon.normal) <= 0) {
        return state.outward;
    }
    constexpr double localFraction = 1. / 16;
    if (fraction <= localFraction) {
        return horizon.normal;
    }
    const double progress = (fraction - localFraction) / (1 - localFraction);
    const double radialWeight = progress * progress * (3 - 2 * progress);
    return world::normalizeVector(world::addVectors(world::scaleVector(horizon.normal, 1 - radialWeight),
                                                    world::scaleVector(state.outward, radialWeight)));
}

std::pair<world::Vector3Double, world::Vector3Double> sightAxes(const FlightState& state,
                                                                world::Vector3Double vertical) {
    const auto right = rotateHorizontal(state.right, state.outward, vertical);
    const auto horizontal = world::computeCrossProduct(vertical, right);
    return {world::addVectors(world::scaleVector(horizontal, horizontalFraction(state.pitchRadians)),
                              world::scaleVector(vertical, std::sin(state.pitchRadians))),
            right};
}

void turn(FlightState& state, const FlightMotion& motion) {
    if (motion.turnRightRadians != 0) {
        const auto side = world::scaleVector(state.right, std::cos(motion.turnRightRadians));
        const auto front = world::scaleVector(heading(state), std::sin(motion.turnRightRadians));
        const auto turned = world::subtractVectors(side, front);
        state.right = world::normalizeVector(world::projectOntoTangentPlane(turned, state.outward));
    }
    state.pitchRadians = std::clamp(state.pitchRadians + motion.lookUpRadians, -quarterTurn, quarterTurn);
    if (motion.speedDoublings != 0) {
        const double exponent =
            std::clamp(std::log2(state.speedMetersPerSecond) + motion.speedDoublings,
                       std::log2(minimumFlightSpeedMetersPerSecond), std::log2(maximumFlightSpeedMetersPerSecond));
        state.speedMetersPerSecond = std::exp2(exponent);
    }
}

// In the plane of travel, rotate both the radius and the component of right along the arc.
// The component perpendicular to that plane stays fixed. No longitude or polar branch is needed.
void followArc(FlightState& state, world::Vector3Double tangent, double angleRadians) {
    const double cosine = std::cos(angleRadians);
    const double sine = std::sin(angleRadians);
    const auto rotated =
        world::addVectors(world::scaleVector(state.outward, cosine), world::scaleVector(tangent, sine));
    const auto change =
        world::subtractVectors(world::scaleVector(tangent, cosine - 1), world::scaleVector(state.outward, sine));
    const auto right =
        world::addVectors(state.right, world::scaleVector(change, world::computeDotProduct(state.right, tangent)));
    state.outward = world::normalizeVector(rotated);
    state.right = world::normalizeVector(world::projectOntoTangentPlane(right, state.outward));
}
} // namespace

world::Vector3Double rotateHorizontal(world::Vector3Double horizontal, world::Vector3Double from,
                                      world::Vector3Double to) {
    if (from == to) {
        return horizontal;
    }
    const auto bisector = world::addVectors(from, to);
    const double projection = world::computeDotProduct(horizontal, to) / (1 + world::computeDotProduct(from, to));
    return world::subtractVectors(horizontal, world::scaleVector(bisector, projection));
}

std::pair<world::Vector3Double, double> flightAxes(const FlightState& turned, const FlightMotion& motion) {
    const auto vertical = sightVertical(turned);
    if (vertical != turned.outward) {
        // Resolve once at the turned start. The collision sweep follows the same constant-climb arc.
        const auto [forward, right] = sightAxes(turned, vertical);
        const auto viewTravel =
            world::addVectors(world::scaleVector(forward, motion.forward), world::scaleVector(right, motion.right));
        const auto travel = world::addVectors(viewTravel, world::scaleVector(vertical, motion.outward));
        // Keep the tangent orthogonal even when the requested view direction is almost radial.
        const auto across = world::computeCrossProduct(turned.outward, travel);
        return {world::computeCrossProduct(across, turned.outward), world::computeDotProduct(travel, turned.outward)};
    }
    const auto tangent =
        world::addVectors(world::scaleVector(heading(turned), motion.forward * horizontalFraction(turned.pitchRadians)),
                          world::scaleVector(turned.right, motion.right));
    return {tangent, motion.outward + motion.forward * std::sin(turned.pitchRadians)};
}

std::optional<double> flightMotionScaleMeters(double commandedMeters, double inputLength) {
    if (!(commandedMeters >= 0 && inputLength >= 0 && std::isfinite(inputLength) &&
          commandedMeters * std::min(inputLength, 1.) <= maximumCoordinateMeters)) {
        return std::nullopt;
    }
    return commandedMeters / std::max(inputLength, 1.);
}

bool validFlight(const FlightState& state) {
    if (state.horizon && !(world::finitePosition(state.horizon->siteMeters) && state.horizon->rangeMeters > 0 &&
                           std::isfinite(state.horizon->rangeMeters) &&
                           std::abs(world::computeVectorLengthSquared(state.horizon->normal) - 1) <= basisTolerance)) {
        return false;
    }
    return world::computeVectorLengthSquared(state.eyeMeters) <= maximumCoordinateMeters * maximumCoordinateMeters &&
           std::abs(world::computeVectorLengthSquared(state.outward) - 1) <= basisTolerance &&
           std::abs(world::computeVectorLengthSquared(state.right) - 1) <= basisTolerance &&
           std::abs(world::computeDotProduct(state.outward, state.right)) <= basisTolerance &&
           std::abs(state.pitchRadians) <= quarterTurn &&
           state.speedMetersPerSecond >= minimumFlightSpeedMetersPerSecond &&
           state.speedMetersPerSecond <= maximumFlightSpeedMetersPerSecond;
}

std::pair<world::Vector3Double, world::Vector3Double> flightSight(const FlightState& state) {
    return sightAxes(state, sightVertical(state));
}

world::Vector3Double flightForward(const FlightState& state) {
    return flightSight(state).first;
}

std::expected<FlightState, std::string> beginFlight(const voxelView::View& site,
                                                    world::Vector3Double centerOfMassMeters) {
    const auto basis = voxelView::project(site, 1, 1);
    if (!basis) {
        return std::unexpected(basis.error());
    }
    constexpr double cameraDistanceMeters = 1.5;
    const auto eye =
        world::addVectors(site.surfaceMeters, world::scaleVector(basis->towardCamera, cameraDistanceMeters));
    auto started =
        moveFlight({eye, basis->right, site.outwardDirection, -site.elevationRadians}, centerOfMassMeters, {});
    if (started) {
        const auto forward = world::scaleVector(basis->towardCamera, -1);
        // A radial sight line has zero horizontal component. A negative roundoff here would
        // put atan2 just beyond the nadir or zenith and reject the site's original heading.
        const double horizontal = world::computeDotProduct(forward, heading(*started));
        started->pitchRadians = std::atan2(world::computeDotProduct(forward, started->outward),
                                           std::abs(horizontal) <= basisTolerance ? 0. : horizontal);
        if (!validFlight(*started)) {
            return std::unexpected("The selected view has no horizontal heading at the flight origin.");
        }
    }
    return started;
}

std::expected<FlightState, std::string> moveFlight(const FlightState& state, world::Vector3Double centerOfMassMeters,
                                                   const FlightMotion& motion) {
    if (!validFlight(state) || !validMotion(motion)) {
        return std::unexpected("Flight requires a valid camera, finite controls and nonnegative time.");
    }
    const auto radial = world::subtractVectors(state.eyeMeters, centerOfMassMeters);
    const double radiusMeters = world::computeVectorLength(radial);
    if (!std::isfinite(radiusMeters) || radiusMeters <= 0) {
        return std::unexpected("The camera needs a radial direction from the planet's center of mass.");
    }
    auto moved = state;
    const auto outward = world::normalizeVector(radial);
    if (world::computeVectorLength(world::subtractVectors(outward, state.outward)) > basisTolerance) {
        moved.outward = outward;
        moved.right = world::normalizeVector(world::projectOntoTangentPlane(state.right, outward));
        if (!validFlight(moved)) {
            return std::unexpected("The changed center of mass leaves no horizontal camera axis.");
        }
    }
    turn(moved, motion);
    const auto [tangent, vertical] = flightAxes(moved, motion);
    const double horizontal = world::computeVectorLength(tangent);
    const auto scale =
        flightMotionScaleMeters(moved.speedMetersPerSecond * motion.elapsedSeconds, std::hypot(horizontal, vertical));
    if (!scale) {
        return std::unexpected("A single flight motion exceeds the supported travel distance.");
    }
    if (*scale == 0 || (horizontal == 0 && vertical == 0)) {
        return moved;
    }
    const double riseMeters = *scale * vertical;
    const double finalRadiusMeters = radiusMeters + riseMeters;
    if (!std::isfinite(finalRadiusMeters) || finalRadiusMeters <= 0) {
        return std::unexpected("The requested flight crosses the planet's center or exceeds coordinate range.");
    }
    if (horizontal > 0) {
        // Integrate horizontal speed / radius exactly for a constant climb rate.
        const double riseFraction = riseMeters / radiusMeters;
        const double arc =
            horizontal * (*scale / radiusMeters) * (riseFraction == 0 ? 1 : std::log1p(riseFraction) / riseFraction);
        followArc(moved, world::scaleVector(tangent, 1 / horizontal), arc);
    }
    moved.eyeMeters = world::addVectors(centerOfMassMeters, world::scaleVector(moved.outward, finalRadiusMeters));
    if (!validFlight(moved)) {
        return std::unexpected("The requested flight exceeds coordinate range.");
    }
    return moved;
}
} // namespace derivean::engine::camera
