#include "motion-contact/fn/ProjectSlidingDrift.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/SlidingSurfaces.hpp"
#include "motion-contact/fn/SlidingTurn.hpp"
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
using Masses = std::array<double, 2>;
using Pair = ContactConstraint;

Vector3Double sum(const CornerVectors& values) {
    return addVectors(addVectors(values[0], values[1]), addVectors(values[2], values[3]));
}

void increment(Pair& destination, const Pair& source, double factor) {
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& current = destination[side][corner];
            current = addVectors(current, scaleVector(source[side][corner], factor));
        }
    }
}

// Consistent P1 mass product. The common factor 1/20 cancels from the projection.
double product(const CornerVectors& first, const CornerVectors& second) {
    double total = computeDotProduct(sum(first), sum(second));
    for (std::size_t corner = 0; corner < 4; ++corner) {
        total += computeDotProduct(first[corner], second[corner]);
    }
    return total;
}

double product(const Pair& first, const Pair& second, const Masses& masses) {
    return masses[0] * product(first[0], second[0]) + masses[1] * product(first[1], second[1]);
}

// Admissible variations have zero mean on EACH element and one common normal speed
// on all six face corners. Each opposite corner then needs minus three times that speed.
Pair admissible(const SlidingSurface& surface, const Masses& masses, const Pair& mode) {
    if (surface.turn) {
        auto direction = mode;
        for (auto& side : direction) {
            const auto mean = scaleVector(sum(side), 0.25);
            for (auto& corner : side) {
                corner = subtractVectors(corner, mean);
            }
        }
        projectTurningDrift(surface, masses, direction, true);
        return direction;
    }
    Pair result;
    double numerator = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto mean = scaleVector(sum(mode[side]), 0.25);
        const auto difference = subtractVectors(mean, mode[side][surface.oppositeCorners[side]]);
        numerator += masses[side] * computeDotProduct(difference, surface.normal);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            result[side][corner] = projectOntoTangentPlane(subtractVectors(mode[side][corner], mean), surface.normal);
        }
    }
    const auto normalSpeed = numerator / (3 * (masses[0] + masses[1]));
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto speed = corner == surface.oppositeCorners[side] ? -3 * normalSpeed : normalSpeed;
            auto& current = result[side][corner];
            current = addVectors(current, scaleVector(surface.normal, speed));
        }
    }
    return result;
}

CornerVectors momentRow(const CornerVectors& values, Vector3Double axis) {
    CornerVectors result;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        result[corner] = computeCrossProduct(values[corner], axis);
    }
    return result;
}
} // namespace

std::optional<ContactConstraint> projectSlidingDrift(const SlidingSurface& surface, std::span<const double> masses,
                                                     const ContactConstraint& initial,
                                                     const ContactConstraint& unconstrained,
                                                     const ContactConstraint& finalVelocities,
                                                     const ContactConstraint& predicted) {
    const Masses localMasses{masses[surface.owners[0]], masses[surface.owners[1]]};
    auto change = finalVelocities;
    increment(change, initial, -1);
    auto mean = initial;
    increment(mean, change, 0.5);
    auto drift = mean;
    projectDrift(surface, masses, drift);
    auto difference = mean;
    increment(difference, drift, -1);
    for (std::size_t side = 0; side < 2; ++side) {
        auto& opposite = drift[side][surface.oppositeCorners[side]];
        opposite = addVectors(opposite, sum(difference[side]));
    }
    auto freeChange = unconstrained;
    increment(freeChange, initial, -1);
    // Only the velocity paired with a zero-mean variation permits a local translation.
    // The predictor offset generally has a nonzero mean, so retain the full free impulse.
    auto relativeMean = mean;
    for (auto& side : relativeMean) {
        const auto reference = side.front();
        for (auto& velocity : side) {
            velocity = subtractVectors(velocity, reference);
        }
    }
    auto angular = relativeMean;
    increment(angular, freeChange, 0.5);
    std::array<Pair, 8> basis;
    std::size_t rank = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        for (auto axis : {Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}, Vector3Double{}}) {
            const bool work = axis == Vector3Double{};
            Pair mode{};
            mode[side] = work ? change[side] : momentRow(angular[side], axis);
            auto direction = admissible(surface, localMasses, mode);
            // Twice-orthogonalized mass rows keep the earlier conditions invariant.
            const auto original = std::sqrt(product(direction, direction, localMasses));
            for (unsigned pass = 0; pass < 2; ++pass) {
                for (std::size_t row = 0; row < rank; ++row) {
                    increment(direction, basis[row], -product(direction, basis[row], localMasses));
                }
            }
            // The free impulse acts at the predictor, the normal impulse at the halfway overlap.
            // Their distinct application points contribute the second term to each moment row.
            auto residual = mean;
            increment(residual, drift, -1);
            auto offset = predicted;
            increment(offset, drift, -1);
            const auto target = work ? product(residual[side], change[side])
                                     : product(residual[side], momentRow(relativeMean[side], axis)) +
                                           0.5 * product(offset[side], momentRow(freeChange[side], axis));
            const auto norm = std::sqrt(product(direction, direction, localMasses));
            constexpr double resolution = 512 * std::numeric_limits<double>::epsilon();
            if (norm <= resolution * original) {
                const auto magnitude = std::sqrt(product(mean, mean, localMasses));
                if (std::abs(localMasses[side] * target) > resolution * original * magnitude) {
                    return std::nullopt;
                }
                continue;
            }
            auto& row = basis[rank++];
            row = {};
            increment(row, direction, 1 / norm);
            increment(drift, row, localMasses[side] * target / norm);
        }
    }
    return drift;
}
} // namespace derivean::simulation::motion
