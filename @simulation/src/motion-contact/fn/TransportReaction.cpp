#include "motion-contact/fn/TransportReaction.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
using Weights = std::array<double, 4>;

// A displaced material label is admissible only on BOTH original faces.
bool supported(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, std::size_t side,
               const Weights& weights) {
    world::ExactPosition site{};
    boost::multiprecision::cpp_rational sum{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (corner == surface.oppositeCorners[side]) {
            continue;
        }
        if (!(weights[corner] >= 0) || !std::isfinite(weights[corner])) {
            return false;
        }
        const auto point = world::exactPlanePosition(extents[surface.owners[side]].cornersMeters[corner]);
        const auto weight = world::rationalCoordinate(weights[corner]);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            site[axis] += weight * point[axis];
        }
        sum += weight;
    }
    if (sum <= 0) {
        return false;
    }
    for (auto& coordinate : site) {
        coordinate /= sum;
    }
    const MotionContact pair{0, surface.owners[0], surface.owners[1], {}, surface.normal};
    auto loads = contactLoads(extents, extents, pair, site, {0, site, {}, surface.normal});
    return loads && *loads && (**loads)[0][surface.oppositeCorners[0]] == Vector3Double{} &&
           (**loads)[1][surface.oppositeCorners[1]] == Vector3Double{};
}

// For the trial chord use a separating plane with normal n - t grad(d.n).
// After division by t each projected corner difference is affine, so both
// endpoints and all corner pairs bound the full interval.
void separate(const MotionStage& start, const SlidingSurface& surface, double seconds, std::span<CornerVectors> drift) {
    const auto& extents = start.matter->fields->extents;
    const auto normal = surface.normal;
    const auto owners = surface.owners;
    Vector3Double gradient{};
    double resolution = 0;
    for (auto owner : owners) {
        const auto& volume = extents[owner];
        const auto planes = volumePlanes(volume);
        const auto bound = velocityResolution(volume, drift[owner]);
        resolution += computeDotProduct(bound, Vector3Double{std::abs(normal.coordinateX), std::abs(normal.coordinateY),
                                                             std::abs(normal.coordinateZ)});
        for (std::size_t corner = 1; corner < 4; ++corner) {
            const auto change = subtractVectors(drift[owner][corner], drift[owner][0]);
            gradient =
                addVectors(gradient, scaleVector(planes[corner].inward, computeDotProduct(normal, change) /
                                                                            (12 * materialVolumeCubicMeters(volume))));
        }
    }
    gradient = projectOntoTangentPlane(gradient, normal);
    double closing = -std::numeric_limits<double>::infinity();
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = 0; second < 4; ++second) {
            if (first == surface.oppositeCorners[0] || second == surface.oppositeCorners[1]) {
                continue;
            }
            const auto position =
                subtractVectors(extents[owners[1]].cornersMeters[second], extents[owners[0]].cornersMeters[first]);
            const auto velocity = subtractVectors(drift[owners[1]][second], drift[owners[0]][first]);
            const double gap = computeDotProduct(normal, velocity) - computeDotProduct(gradient, position);
            closing = std::max({closing, -gap, -gap + seconds * computeDotProduct(gradient, velocity)});
        }
    }
    if (closing + resolution <= 0) {
        return;
    }
    for (std::size_t side = 0; side < 2; ++side) {
        const auto change = scaleVector(normal, (side == 0 ? -0.5 : 0.5) * (closing + resolution));
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& rate = drift[owners[side]][corner];
            rate = addVectors(rate, scaleVector(change, corner == surface.oppositeCorners[side] ? -3 : 1));
        }
    }
}

// Impose zero net work of the frictionless reaction in the subspace of
// tangent variations with zero mean on each owner. M acts there as m I/20.
bool projectWork(const MotionStage& start, const MotionForces& freeForces, const SlidingSurface& surface,
                 double seconds, const ContactConstraint& velocityChanges, std::span<CornerVectors> drift) {
    const auto& masses = start.gravity.mechanics.field->massesKilograms;
    double target = 0, mobility = 0;
    ContactConstraint direction{};
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        Vector3Double total{}, changeTotal{}, meanTotal{}, freeTotal{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto velocity = start.mesh.velocities[owner][corner];
            const auto change = velocityChanges[side][corner];
            const auto mean = addVectors(velocity, scaleVector(change, 0.5));
            const auto displacement = drift[owner][corner];
            const auto freeChange = scaleVector(freeForces.accelerationMetersPerSecondSquared[owner][corner], seconds);
            total = addVectors(total, displacement);
            changeTotal = addVectors(changeTotal, change);
            meanTotal = addVectors(meanTotal, mean);
            freeTotal = addVectors(freeTotal, freeChange);
            target += masses[owner] * (computeDotProduct(mean, change) - computeDotProduct(displacement, freeChange));
            direction[side][corner] = projectOntoTangentPlane(freeChange, surface.normal);
        }
        target += masses[owner] * (computeDotProduct(meanTotal, changeTotal) - computeDotProduct(total, freeTotal));
        for (auto& change : direction[side]) {
            change = subtractVectors(change, scaleVector(projectOntoTangentPlane(freeTotal, surface.normal), 0.25));
            mobility += masses[owner] * computeDotProduct(change, change);
        }
    }
    if (target == 0) {
        return true;
    }
    if (!(mobility > 0) || !std::isfinite(target / mobility)) {
        return false;
    }
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& displacement = drift[surface.owners[side]][corner];
            displacement = addVectors(displacement, scaleVector(direction[side][corner], target / mobility));
        }
    }
    return true;
}
} // namespace

std::expected<void, MotionError> transportReaction(const MotionStage& start, const MotionStage& middle,
                                                   const MotionForces& freeForces, const SlidingSurface& surface,
                                                   double seconds, std::span<CornerVectors> finalVelocities,
                                                   std::span<CornerVectors> averageVelocities,
                                                   std::span<const MotionWork> work) {
    const auto& extents = start.matter->fields->extents;
    const auto normal = surface.normal;
    const auto& masses = start.gravity.mechanics.field->massesKilograms;
    const auto owners = surface.owners;
    std::array<double, 2> magnitude{};
    std::array<Weights, 2> weights{};
    // The drift projection amplifies subtraction errors between large stored velocities.
    // Carry the pressureKick increments and the arm correction directly into the work calculation.
    ContactConstraint velocityChanges{};
    std::array<Vector3Double, 2> trace{};
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = owners[side];
        const auto sign = side == 0 ? -1. : 1.;
        const auto reaction = work[owner].pressureImpulseKilogramMetersPerSecond;
        magnitude[side] = sign * computeDotProduct(normal, reaction);
        if (reaction == Vector3Double{}) {
            return {};
        }
        if (!(magnitude[side] > 0)) {
            return std::unexpected(MotionError{"invalid initial sliding reaction", owner});
        }
        // Recover the centre of pressure from M delta v. Its weights sum to one.
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto constrained = middle.forces.accelerationMetersPerSecondSquared[owner][corner];
            velocityChanges[side][corner] = scaleVector(constrained, seconds);
            const auto acceleration =
                subtractVectors(constrained, freeForces.accelerationMetersPerSecondSquared[owner][corner]);
            const auto weight =
                0.2 + sign * seconds * masses[owner] / (20 * magnitude[side]) * computeDotProduct(normal, acceleration);
            weights[side][corner] = weight;
            trace[side] = addVectors(trace[side], scaleVector(start.mesh.velocities[owner][corner], weight));
        }
    }
    const auto common = scaleVector(addVectors(trace[0], trace[1]), 0.5);
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = owners[side];
        const auto& volume = extents[owner];
        const auto planes = volumePlanes(volume);
        // dN/dt = grad N . (v_site - v_material). Its linear time integral
        // changes the arm but neither the normal direction nor the resultant.
        const auto displacement =
            scaleVector(projectOntoTangentPlane(subtractVectors(common, trace[side]), normal), 0.5 * seconds);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const double change =
                computeDotProduct(displacement, planes[corner].inward) / (6 * materialVolumeCubicMeters(volume));
            weights[side][corner] += change;
            const auto correction =
                scaleVector(normal, (side == 0 ? -1 : 1) * change * 20 * magnitude[side] / masses[owner]);
            auto& final = finalVelocities[owner][corner];
            auto& average = averageVelocities[owner][corner];
            velocityChanges[side][corner] = addVectors(velocityChanges[side][corner], correction);
            final = addVectors(final, correction);
            average = addVectors(average, scaleVector(correction, 0.5));
        }
        if (!supported(surface, extents, side, weights[side])) {
            return std::unexpected(MotionError{
                .reason = "initial pressure arm leaves the overlap", .point = owner, .shorterStepMayHelp = true});
        }
    }
    separate(start, surface, seconds, averageVelocities);
    if (!projectWork(start, freeForces, surface, seconds, velocityChanges, averageVelocities)) {
        return std::unexpected(MotionError{
            .reason = "singular pressure work on a turning trace", .point = owners[0], .shorterStepMayHelp = true});
    }
    separate(start, surface, seconds, averageVelocities);
    return {};
}
} // namespace derivean::simulation::motion
