#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/SpinningSection.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
using Coordinate = SpinningSection::Coordinate;

Vector3Double gradient(const world::MaterialVolume& extent, const CornerVectors& rates, Vector3Double direction) {
    const auto planes = volumePlanes(extent);
    const auto scale = 6 * materialVolumeCubicMeters(extent);
    Vector3Double derivative{};
    for (std::size_t corner = 1; corner < 4; ++corner) {
        const auto difference = subtractVectors(rates[corner], rates[0]);
        derivative = addVectors(derivative,
                                scaleVector(planes[corner].inward, computeDotProduct(difference, direction) / scale));
    }
    return derivative;
}

Coordinate dominant(Vector3Double direction) {
    return *std::ranges::max_element(world::coordinateAxes, {}, [&](auto member) {
        return std::abs(direction.*member);
    });
}
} // namespace

std::optional<SlidingTurn> spinningTurn(const MotionStage& stage, const SlidingSurface& surface, Vector3Double slip,
                                        double uncertainty, double seconds) {
    const auto normal = surface.normal;
    const auto vertical = dominant(normal);
    const auto longitudinal = dominant(slip);
    if (vertical == longitudinal) {
        return {};
    }
    const auto transverse = *std::ranges::find_if(world::coordinateAxes, [&](auto member) {
        return member != vertical && member != longitudinal;
    });
    const auto along = -(normal.*longitudinal) / (normal.*vertical);
    const auto across = -(normal.*transverse) / (normal.*vertical);
    Vector3Double basis{}, axis{};
    basis.*transverse = 1;
    axis.*longitudinal = 1;
    axis.*vertical = along;
    double spin = 0;
    double maximum = 0, width = 0, tilt = 0, shear = 0, acceleration = 0, strain = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto& volume = stage.matter->fields->extents[owner];
        const auto& rates = stage.mesh.velocities[owner];
        const auto minimum = volume.cornersMeters[(surface.oppositeCorners[side] + 1) % 4];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const auto position = volume.cornersMeters[corner];
            maximum = std::max(maximum, std::abs(position.*transverse));
            width = std::max(width, std::abs(position.*transverse - minimum.*transverse));
            strain = std::max(strain, computeVectorLength(subtractVectors(
                                          rates[corner], rates[(surface.oppositeCorners[side] + 1) % 4])));
            acceleration = std::max(
                acceleration, computeVectorLength(stage.forces.accelerationMetersPerSecondSquared[owner][corner]));
        }
        world::Vector3Double perpendicular{};
        perpendicular.*transverse = 1;
        perpendicular.*vertical = across;
        spin += 0.25 * (computeDotProduct(gradient(volume, rates, perpendicular), axis) -
                        computeDotProduct(gradient(volume, rates, axis), perpendicular));
        const auto derivative = gradient(volume, rates, normal);
        tilt += 0.5 * (derivative.*transverse + across * (derivative.*vertical)) / (normal.*vertical);
        shear += 0.5 * computeDotProduct(gradient(volume, rates, basis), axis);
    }
    if (!(width > 0) || std::abs(tilt) * width <= uncertainty || std::abs(spin) * width <= uncertainty) {
        return {};
    }
    const auto deformation = seconds * (strain + seconds * acceleration) / width;
    const auto resolution = uncertainty + deformation * computeVectorLength(slip);
    if (std::abs(slip.*transverse) > resolution) {
        return {};
    }
    for (auto owner : surface.owners) {
        const auto derivative = gradient(stage.matter->fields->extents[owner], stage.mesh.velocities[owner], normal);
        if (std::abs(computeDotProduct(derivative, axis)) * width > resolution) {
            return {};
        }
    }
    // A slope change smaller than the first-order deformation error must
    // not consume the mantissa needed for the coordinates on that plane.
    const auto change = seconds * tilt;
    const auto error = std::abs(change) * deformation + seconds * uncertainty / width;
    if (!(error > 0) || !std::isfinite(error)) {
        return {};
    }
    auto scale = std::exp2(std::ceil(std::log2(error)) + 1);
    if (std::abs(change - std::nearbyint(change / scale) * scale) > error) {
        scale *= 0.5;
    }
    const auto rounded = std::nearbyint(change / scale) * scale;
    if (!(std::abs(rounded) > 0)) {
        return {};
    }
    const auto direction = normalizeVector(axis);
    SlidingTurn turn{direction, normalizeVector(computeCrossProduct(normal, direction))};
    // Keep the placement within the local rounding budget (motion-layers.md).
    // Half a storage spacing resolves the two-unit midpoint shift. In these
    // units the endpoint needs 6 + 1/2 for rounding + 1 for storage. The
    // midpoint rate needs 2(2 + 1/2 + 1). Coarser storage cannot enlarge
    // the local shift. Both stored chords still require exact support.
    const auto local = 4 * (std::nextafter(width, std::numeric_limits<double>::infinity()) - width);
    const auto storage = 0.5 * (std::nextafter(maximum, std::numeric_limits<double>::infinity()) - maximum);
    const auto budget = 512 * std::numeric_limits<double>::epsilon() * width;
    const auto spacing = 7.5 * storage <= budget ? std::max(local, storage) : local;
    turn.spin = SpinningSection{longitudinal,
                                transverse,
                                vertical,
                                along,
                                across,
                                rounded / seconds,
                                shear * tilt * (slip.*longitudinal) * (normal.*vertical) > 0 ? shear : 0.,
                                spacing};
    return turn;
}
} // namespace derivean::simulation::motion
