#include "motion-contact/fn/RepresentSection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <cmath>
#include <limits>

namespace derivean::simulation::motion {
namespace {
double increment(double position, double rate, double seconds) {
    const auto bound = std::max(std::abs(position), std::abs(position + seconds * rate));
    return 2 * (std::nextafter(bound, std::numeric_limits<double>::infinity()) - bound);
}
} // namespace

// In each Cartesian component write d = axis/axis[k] d[k] + a + b eta.
// Use one representable displacement for each coefficient, shared across
// both bodies. The chord still needs exact support at both sample times.
bool representSection(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, double seconds,
                      ContactConstraint& drift) {
    if (!surface.turn || surface.turn->spin) {
        return false;
    }
    const auto axis = surface.turn->axis;
    const auto& fractions = surface.turn->transverseFractions;
    const auto major = *std::ranges::max_element(world::coordinateAxes, {}, [&](auto member) {
        return std::abs(axis.*member);
    });
    const auto direction = [&](auto member) {
        return (axis.*member) / (axis.*major);
    };
    world::Vector3Double spacing{}, lower{}, upper{};
    std::array<std::array<double, 4>, 2> independentSpacing{};
    bool coupled = false;
    for (auto member : world::coordinateAxes) {
        if (member != major && axis.*member != 0) {
            coupled = true;
        }
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                if (corner == surface.oppositeCorners[side]) {
                    continue;
                }
                const auto rate = drift[side][corner];
                const auto position = extents[surface.owners[side]].cornersMeters[corner];
                const auto step = increment(position.*member, rate.*member, seconds);
                spacing.*member = std::max(spacing.*member, step);
                if (axis.*member != 0) {
                    auto& local = independentSpacing[side][corner];
                    local = std::max(local, step);
                }
                const auto transverse = rate.*member - direction(member) * (rate.*major);
                if (fractions[side][corner] == 0) {
                    lower.*member = transverse;
                }
                if (fractions[side][corner] == 1) {
                    upper.*member = transverse;
                }
            }
        }
    }
    if (!coupled) {
        return false;
    }
    const auto rounded = [&](double value, double scale) {
        return std::nearbyint(value * seconds / scale) * scale / seconds;
    };
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            auto& current = drift[side][corner];
            const double independent = rounded(current.*major, independentSpacing[side][corner]);
            for (auto member : world::coordinateAxes) {
                const auto transverse =
                    rounded(lower.*member, spacing.*member) +
                    fractions[side][corner] * rounded((upper.*member) - (lower.*member), 2 * (spacing.*member));
                const auto next = independent * direction(member) + transverse;
                drift[side][surface.oppositeCorners[side]].*member += current.*member - next;
                current.*member = next;
            }
        }
    }
    return true;
}

// The longitudinal coordinate is free in the section. Eliminate one such
// unknown per side using the same P1 work row, with the opposite vertex
// determined by the zero-mean condition.
void preserveSectionWork(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, double seconds,
                         const ContactConstraint& initial, const ContactConstraint& finalVelocities,
                         ContactConstraint& drift) {
    const auto axis = surface.turn->axis;
    for (std::size_t side = 0; side < 2; ++side) {
        auto& rates = drift[side];
        const auto opposite = surface.oppositeCorners[side];
        const auto change = [&](std::size_t index) {
            return subtractVectors(finalVelocities[side][index], initial[side][index]);
        };
        double best = 0, gradient = 0, target = 0;
        std::size_t selected = opposite;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == opposite) {
                continue;
            }
            const auto mean = addVectors(initial[side][corner], scaleVector(change(corner), 0.5));
            const auto response = subtractVectors(change(corner), change(opposite));
            target += computeDotProduct(subtractVectors(mean, rates[corner]), response);
            const auto effectiveness = computeDotProduct(axis, response);
            const auto location = extents[surface.owners[side]].cornersMeters[corner];
            const auto scale = computeVectorLength(location) + seconds * computeVectorLength(rates[corner]);
            if (scale > 0 && std::abs(effectiveness) / scale > best) {
                best = std::abs(effectiveness) / scale;
                gradient = effectiveness;
                selected = corner;
            }
        }
        if (selected != opposite) {
            const auto correction = scaleVector(axis, target / gradient);
            rates[selected] = addVectors(rates[selected], correction);
            rates[opposite] = subtractVectors(rates[opposite], correction);
        }
    }
}
} // namespace derivean::simulation::motion
