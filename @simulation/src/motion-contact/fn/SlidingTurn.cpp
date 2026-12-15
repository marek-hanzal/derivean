#include "motion-contact/fn/SlidingTurn.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/RuledContact.hpp"
#include "motion-contact/fn/SpinningSection.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <array>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
// Ascending corner order for each opposing apex keeps ties and sums deterministic.
constexpr std::array<std::array<std::size_t, 3>, 4> faceCorners{{{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}}};

// Limit normal transport by the P1 trace gradient and the speed relative
// to the apex. A label sliding along the face samples only the tangential
// derivative. Both displacement bounds are O(h²) even below coordinate resolution.
std::array<double, 3> slidingLimits(const MotionStage& stage, const SlidingSurface& surface, double slipSpeed,
                                    double seconds) {
    double variation = 0, normalTransportRate = 0, slidingTransportRate = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto& volume = stage.matter->fields->extents[owner];
        const auto& other = stage.matter->fields->extents[surface.owners[1 - side]];
        const auto planes = volumePlanes(volume);
        const auto& rates = stage.mesh.velocities[owner];
        double maximum = 0, relativeSpeed = 0;
        Vector3Double gradient{};
        for (auto index : faceCorners[surface.oppositeCorners[side]]) {
            const auto relative = subtractVectors(rates[index], rates[surface.oppositeCorners[side]]);
            relativeSpeed = std::max(relativeSpeed, computeVectorLength(relative));
            gradient =
                addVectors(gradient, scaleVector(planes[index].inward, computeDotProduct(relative, surface.normal)));
            double distance = std::numeric_limits<double>::infinity();
            Vector3Double offset{};
            for (auto tip : faceCorners[surface.oppositeCorners[1 - side]]) {
                const auto edge = subtractVectors(volume.cornersMeters[index], other.cornersMeters[tip]);
                if (computeVectorLength(edge) < distance) {
                    distance = computeVectorLength(edge);
                    offset = edge;
                }
            }
            Vector3Double change{};
            for (std::size_t corner = 1; corner < 4; ++corner) {
                const auto weight =
                    computeDotProduct(planes[corner].inward, offset) / (6 * materialVolumeCubicMeters(volume));
                change = addVectors(change, scaleVector(subtractVectors(rates[corner], rates[0]), weight));
            }
            maximum = std::max(maximum, computeVectorLength(projectOntoTangentPlane(change, surface.normal)));
        }
        variation += maximum;
        const auto gradientScale = computeVectorLength(gradient);
        const auto determinant = 6 * materialVolumeCubicMeters(volume);
        normalTransportRate += gradientScale * relativeSpeed / determinant;
        const auto alongFace = computeVectorLength(projectOntoTangentPlane(gradient, surface.normal));
        slidingTransportRate += std::max(gradientScale * relativeSpeed, alongFace * slipSpeed) / determinant;
    }
    return {variation, std::min(variation, seconds * normalTransportRate),
            std::min(variation, seconds * slidingTransportRate)};
}

// Only the normal trace can use the same local transport bound as a flat
// section. A transverse change beyond reconstruction error would erase spin.
bool setCompatibleTurn(const MotionStage& stage, SlidingSurface& surface, const SlidingTurn& turn,
                       double normalTransport, double slidingTransport, double seconds) {
    const auto [first, second] = surface.owners;
    const auto& velocities = stage.mesh.velocities;
    const auto& masses = stage.gravity.mechanics.field->massesKilograms;
    ContactConstraint projected{velocities[first], velocities[second]};
    surface.turn = turn;
    projectTurningDrift(surface, {masses[first], masses[second]}, projected, false);
    const auto& volumes = stage.matter->fields->extents;
    const auto resolution = addVectors(velocityResolution(volumes[first], velocities[first]),
                                       velocityResolution(volumes[second], velocities[second]));
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        // Include the opposite corner. It absorbs the sum of all three face corrections.
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto initial = velocities[owner][corner];
            const auto change = subtractVectors(projected[side][corner], initial);
            const auto offsetSpeed = computeDotProduct(change, surface.normal);
            const auto site = volumes[owner].cornersMeters[corner];
            const auto unchanged = [&](double duration) {
                return addVectors(site, scaleVector(initial, duration)) ==
                       addVectors(site, scaleVector(projected[side][corner], duration));
            };
            const auto bound = unchanged(seconds / 2) && unchanged(seconds) ? slidingTransport : normalTransport;
            const auto normal = std::clamp(offsetSpeed, -bound, bound);
            if (!std::ranges::all_of(world::coordinateAxes, [&](auto axis) {
                    return std::abs(change.*axis - normal * (surface.normal.*axis)) <= resolution.*axis;
                })) {
                surface.turn.reset();
                return false;
            }
        }
    }
    return true;
}
} // namespace

bool setSlidingTurn(const MotionStage& stage, SlidingSurface& surface, Vector3Double slip, double uncertainty,
                    double durationSeconds) {
    const auto tangent = projectOntoTangentPlane(slip, surface.normal);
    const auto [variation, normalTransport, slidingTransport] =
        slidingLimits(stage, surface, computeVectorLength(tangent), durationSeconds);
    if (auto spin = spinningTurn(stage, surface, slip, uncertainty, durationSeconds)) {
        surface.turn = *spin;
        return true;
    }
    if (auto common = ruledContact(stage, surface, slip, uncertainty, variation)) {
        return setCompatibleTurn(stage, surface, *common, normalTransport, slidingTransport, durationSeconds);
    }
    const auto normal = surface.normal;
    const auto axis = normalizeVector(tangent);
    const auto transverse = normalizeVector(computeCrossProduct(normal, axis));
    SlidingTurn turn{axis, transverse};
    const auto& extents = stage.matter->fields->extents;
    const auto origin = extents[surface.owners.front()].cornersMeters.front();
    double lower = std::numeric_limits<double>::infinity(), upper = -lower;
    Vector3Double first{}, last{};
    double minimumRate = lower, maximumRate = upper;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto& velocities = stage.mesh.velocities[owner];
        const auto& volume = extents[owner];
        for (auto corner : faceCorners[surface.oppositeCorners[side]]) {
            const auto coordinate =
                computeDotProduct(subtractVectors(volume.cornersMeters[corner], origin), transverse);
            turn.transverseFractions[side][corner] = coordinate;
            const auto speed = computeDotProduct(normal, velocities[corner]);
            minimumRate = std::min(minimumRate, speed);
            maximumRate = std::max(maximumRate, speed);
            if (coordinate < lower) {
                lower = coordinate;
                first = velocities[corner];
            }
            if (coordinate > upper) {
                upper = coordinate;
                last = velocities[corner];
            }
        }
    }
    const auto flat = maximumRate - minimumRate <= uncertainty + normalTransport;
    turn.normalSpeedDifference = computeDotProduct(subtractVectors(last, first), normal);
    if (!(upper > lower) || std::abs(turn.normalSpeedDifference) <= uncertainty) {
        return flat;
    }
    for (std::size_t side = 0; side < 2; ++side) {
        for (auto corner : faceCorners[surface.oppositeCorners[side]]) {
            auto& coordinate = turn.transverseFractions[side][corner];
            coordinate = (coordinate - lower) / (upper - lower);
        }
    }
    return setCompatibleTurn(stage, surface, turn, normalTransport, slidingTransport, durationSeconds) || flat;
}

// For n(t)=n-t grad(v_n), the relative normal displacement on a straight
// predictor has a quadratic term -t^2 grad(v_n) dot (v_2-v_1). Bound it on
// the two triangles by extrema at vertices. Only the predictor changes.
// The last outward increment covers storage of the two initial traces.
void constrainTurningPredictor(const MotionStage& stage, const SlidingSurface& surface,
                               std::span<CornerVectors> predictor, double seconds, double uncertainty) {
    const auto& extents = stage.matter->fields->extents;
    const auto [first, second] = surface.owners;
    const auto& volume = extents[first];
    const auto planes = volumePlanes(volume);
    const auto& velocities = stage.mesh.velocities;
    const auto normal = surface.normal;
    const auto reference = velocities[first][(surface.oppositeCorners[0] + 1) % 4];
    Vector3Double gradient{};
    for (auto corner : faceCorners[surface.oppositeCorners[0]]) {
        const auto velocity = subtractVectors(velocities[first][corner], reference);
        gradient =
            addVectors(gradient, scaleVector(planes[corner].inward, computeDotProduct(velocity, normal) /
                                                                        (6 * materialVolumeCubicMeters(volume))));
    }
    gradient = projectOntoTangentPlane(gradient, normal);
    double closing = 0;
    for (auto lower : faceCorners[surface.oppositeCorners[0]]) {
        for (auto upper : faceCorners[surface.oppositeCorners[1]]) {
            auto difference = subtractVectors(velocities[second][upper], velocities[first][lower]);
            closing = std::max(closing, computeDotProduct(gradient, difference));
        }
    }
    const auto& masses = stage.gravity.mechanics.field->massesKilograms;
    const auto rate = (seconds * closing + uncertainty) / (masses[first] + masses[second]);
    for (std::size_t side = 0; side < 2; side++) {
        const auto offset = scaleVector(normal, (side == 0 ? -1 : 1) * rate * masses[surface.owners[1 - side]]);
        for (auto& velocity : predictor[surface.owners[side]]) {
            velocity = addVectors(velocity, offset);
        }
    }
}

void projectTurningDrift(const SlidingSurface& surface, const std::array<double, 2>& masses, ContactConstraint& drift,
                         bool variation) {
    const auto& turn = *surface.turn;
    if (turn.spin) {
        return;
    }
    const auto slope = variation ? 0. : turn.normalSpeedDifference;
    // The transverse speed is affine across the section. Eliminating the opposite
    // corner at fixed element mean gives the two-column Gram matrix Bᵀ(I+11ᵀ)B.
    double constant = 0, mixed = 0, square = 0, translation = 0, stretch = 0, normal = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        double sum = 0, squared = 0, total = 0, moment = 0;
        const double mass = masses[side];
        for (auto corner : faceCorners[surface.oppositeCorners[side]]) {
            const auto coordinate = turn.transverseFractions[side][corner];
            const auto speed = computeDotProduct(drift[side][corner], turn.transverse);
            sum += coordinate;
            squared += coordinate * coordinate;
            total += speed;
            moment += coordinate * speed;
            normal += mass * (computeDotProduct(drift[side][corner], surface.normal) - coordinate * slope);
        }
        constant += 12 * mass;
        mixed += 4 * sum * mass;
        square += (squared + sum * sum) * mass;
        translation += 4 * total * mass;
        stretch += (moment + sum * total) * mass;
    }
    const auto gradient = (stretch - mixed * translation / constant) / (square - mixed * mixed / constant);
    const auto intercept = (translation - gradient * mixed) / constant;
    const auto normalSpeed = normal / (3 * (masses[0] + masses[1]));
    for (std::size_t side = 0; side < 2; ++side) {
        auto& opposite = drift[side][surface.oppositeCorners[side]];
        for (auto corner : faceCorners[surface.oppositeCorners[side]]) {
            auto& rate = drift[side][corner];
            const auto coordinate = turn.transverseFractions[side][corner];
            const auto across = intercept + coordinate * gradient;
            const auto vertical = normalSpeed + coordinate * slope;
            if (across == computeDotProduct(rate, turn.transverse) &&
                vertical == computeDotProduct(rate, surface.normal)) {
                continue;
            }
            const auto longitudinal = scaleVector(turn.axis, computeDotProduct(rate, turn.axis));
            const auto lateral = scaleVector(turn.transverse, across);
            const auto elevation = scaleVector(surface.normal, vertical);
            const auto next = addVectors(longitudinal, addVectors(lateral, elevation));
            opposite = addVectors(opposite, subtractVectors(rate, next));
            rate = next;
        }
    }
}
} // namespace derivean::simulation::motion
