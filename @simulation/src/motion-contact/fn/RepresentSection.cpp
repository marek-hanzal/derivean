#include "motion-contact/fn/RepresentSection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <cmath>
#include <limits>

namespace derivean::simulation::motion {
namespace {
double increment(double position, double rate, double seconds) {
    const auto bound = std::max(std::abs(position), std::abs(position + seconds * rate));
    return 2 * (std::nextafter(bound, std::numeric_limits<double>::infinity()) - bound);
}

// An opposite change at two vertices preserves the mean. Its P1 work derivative
// is the difference of the kicks. Pick the smallest change that restores work
// while keeping both stored samples exactly fixed.
bool restoreAtFixedSamples(const world::MaterialVolume& volume, double seconds, const CornerVectors& initial,
                           const CornerVectors& finalVelocities, CornerVectors& rates, double target, double limit) {
    const auto unchanged = [&](std::size_t corner, world::Vector3Double candidate) {
        const auto origin = volume.cornersMeters[corner];
        for (const double time : {0.5 * seconds, seconds}) {
            if (addVectors(origin, scaleVector(candidate, time)) !=
                addVectors(origin, scaleVector(rates[corner], time))) {
                return false;
            }
        }
        return true;
    };
    double best = 0;
    auto adjusted = rates;
    for (std::size_t first = 0; first < 4; ++first) {
        const auto firstChange = subtractVectors(finalVelocities[first], initial[first]);
        for (std::size_t second = first + 1; second < 4; ++second) {
            const auto gradient =
                subtractVectors(firstChange, subtractVectors(finalVelocities[second], initial[second]));
            for (auto component : world::coordinateAxes) {
                if (std::abs(gradient.*component) <= best) {
                    continue;
                }
                const auto correction = target / (gradient.*component);
                if (!std::isfinite(correction) || std::abs(correction) > limit) {
                    continue;
                }
                auto left = rates[first], right = rates[second];
                left.*component += correction;
                right.*component -= correction;
                if (world::finitePosition(left) && world::finitePosition(right) && unchanged(first, left) &&
                    unchanged(second, right)) {
                    best = std::abs(gradient.*component);
                    adjusted = rates;
                    adjusted[first] = left;
                    adjusted[second] = right;
                }
            }
        }
    }
    rates = adjusted;
    return best > 0;
}

// Unequal coordinate spacings can rotate a nominally longitudinal
// displacement. Only a displacement along the actual axis preserves the section.
bool alongSection(world::Vector3Double position, world::Vector3Double axis, world::Vector3Double before,
                  world::Vector3Double after, double seconds) {
    for (double duration : {0.5 * seconds, seconds}) {
        const auto first = addVectors(position, scaleVector(before, duration));
        const auto last = addVectors(position, scaleVector(after, duration));
        if (!world::finitePosition(first) || !world::finitePosition(last)) {
            return false;
        }
        const auto change = world::faceDifference(world::exactPlanePosition(last), world::exactPlanePosition(first));
        if (world::faceCrossProduct(change, world::exactPlanePosition(axis)) != world::ExactPosition{}) {
            return false;
        }
    }
    return true;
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
    int majorExponent = 0;
    const auto majorSignificand = std::frexp(std::abs(axis.*major), &majorExponent);
    for (auto member : world::coordinateAxes) {
        int exponent = 0;
        const bool nested = std::frexp(std::abs(axis.*member), &exponent) == majorSignificand;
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
                    // A power-of-two direction gives nested displacement grids. Keep the change
                    // at half time within one coordinate spacing, even for nearly axial slip.
                    if (nested && exponent < majorExponent) {
                        const double along = std::ldexp(step, majorExponent - exponent);
                        const double displacement = (rate.*major) * seconds;
                        if (std::isfinite(along) && std::isfinite(displacement) &&
                            std::abs(std::remainder(displacement, along)) <= step) {
                            local = std::max(local, along);
                        }
                    }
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

// Represent the coupled section once, then solve the P1 work row within
// the stored samples if possible. The remaining free direction is longitudinal,
// paired with the opposite vertex to keep the element mean unchanged.
void preserveSectionWork(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, double seconds,
                         const ContactConstraint& initial, const ContactConstraint& finalVelocities,
                         ContactConstraint& drift) {
    const auto axis = surface.turn->axis;
    const auto projected = drift;
    const bool coupled = representSection(surface, extents, seconds, drift);
    for (std::size_t side = 0; side < 2; ++side) {
        auto& rates = drift[side];
        const auto& volume = extents[surface.owners[side]];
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
            const auto location = volume.cornersMeters[corner];
            const auto scale =
                coupled ? 1.0 : computeVectorLength(location) + seconds * computeVectorLength(rates[corner]);
            if (scale > 0 && std::abs(effectiveness) / scale > best) {
                best = std::abs(effectiveness) / scale;
                gradient = effectiveness;
                selected = corner;
            }
        }
        double limit = 0;
        if (coupled) {
            // A pair correction changes two velocities. Bound their total variation
            // by the actual representation change, even for a near-zero work derivative.
            for (std::size_t corner = 0; corner < 4; ++corner) {
                limit += 0.5 * computeVectorLength(subtractVectors(rates[corner], projected[side][corner]));
            }
            if (target == 0 || !(limit > 0) || !std::isfinite(limit) ||
                restoreAtFixedSamples(volume, seconds, initial[side], finalVelocities[side], rates, target, limit)) {
                continue;
            }
        }
        if (selected != opposite) {
            const auto correction = scaleVector(axis, target / gradient);
            const auto next = addVectors(rates[selected], correction);
            if (coupled && (!world::finitePosition(correction) || computeVectorLength(correction) > limit ||
                            !alongSection(volume.cornersMeters[selected], axis, rates[selected], next, seconds))) {
                // Keep the representable chord subject to the full work and balance checks.
                continue;
            }
            rates[selected] = next;
            rates[opposite] = subtractVectors(rates[opposite], correction);
        }
    }
}
} // namespace derivean::simulation::motion
