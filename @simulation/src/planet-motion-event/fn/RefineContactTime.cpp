#include "planet-motion-event/fn/RefineContactTime.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/CanShorten.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::motion {
namespace {
bool overlapAtEnd(const world::moving::CornerPaths& paths) {
    world::MaterialVolume first{};
    world::MaterialVolume second{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        first.cornersMeters[corner] = paths[corner].back();
        second.cornersMeters[corner] = paths[corner + 4].back();
    }
    return interiorsIntersect(first, second);
}

// Find adjacent representable durations on either side of the first impact of this pair.
// Only the proposed cut uses this local search. Acceptance rechecks the full moving mesh.
std::expected<std::optional<double>, MotionError> safeDuration(const MotionStage& start, const MotionContact& contact,
                                                               std::span<const CornerVectors> velocities,
                                                               double seconds, double sweptSeconds,
                                                               std::stop_token cancellation) {
    const auto first = contact.firstPoint;
    const auto second = contact.secondPoint;
    const auto& original = start.matter->fields->extents;
    const bool connected = start.mesh.components[first] == start.mesh.components[second];
    double lower = 0;
    double upper = sweptSeconds;
    double probe = seconds;
    bool bracketed = false;
    constexpr unsigned estimateAttempts = 4;
    for (unsigned iteration = 0; iteration < 80; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"motion cancelled", first});
        }
        world::moving::CornerPaths paths;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            for (auto point : {first, second}) {
                const auto position = original[point].cornersMeters[corner];
                const auto shift = scaleVector(velocities[point][corner], probe);
                paths[corner + (point == first ? 0 : 4)] = {position, addVectors(position, shift)};
            }
        }
        // Strict overlap proves a hit before the endpoint. Disjoint endpoints still need a full sweep.
        if (iteration >= estimateAttempts && overlapAtEnd(paths)) {
            upper = probe;
            bracketed = true;
        } else {
            auto event = world::moving::sweptContact(paths, connected);
            if (!event) {
                return std::unexpected(MotionError{event.error(), first});
            }
            if (*event) {
                const double fraction = (*event)->timeFraction;
                if (fraction == 1) {
                    return probe;
                }
                upper = probe;
                bracketed = true;
                if (iteration < estimateAttempts && fraction > 0) {
                    // Step just across the root to bracket it quickly. This is not a contact tolerance.
                    const double estimate = probe * (2 * fraction - 1);
                    if (estimate > lower && estimate < upper) {
                        probe = estimate;
                        continue;
                    }
                }
            } else {
                lower = probe;
                if (probe == sweptSeconds) {
                    return std::nullopt;
                }
                if (!bracketed) {
                    // A cut just before impact can be many orders shorter than the full interval.
                    // Keep the bracket local so subdivision resolves the exponent of the event time.
                    probe = iteration == 0 ? std::min(upper, 2 * probe) : upper;
                    continue;
                }
            }
        }
        probe = std::midpoint(lower, upper);
        if (probe == lower || probe == upper) {
            return lower;
        }
    }
    return std::nullopt;
}
} // namespace

std::unexpected<MotionError> refineContactTime(const MotionStage& start, std::uint64_t revision,
                                               const MotionContact& contact, double sweptSeconds,
                                               MaterialProvider material, std::stop_token cancellation) {
    const double original = sweptSeconds * contact.timeFraction;
    if (!(original > 0)) {
        // The acceleration constraint has already acted. There is no positive interval to bracket.
        return std::unexpected(MotionError{"unresolved initial contact after normal reaction", contact.firstPoint});
    }
    const auto request = [&](double seconds) {
        return std::unexpected(MotionError{"motion reaches a new material contact", contact.firstPoint, 0,
                                           seconds > 0 && seconds < sweptSeconds ? seconds : sweptSeconds * 0.5});
    };
    const auto count = start.mesh.nodes.size();
    std::vector<CornerVectors> finalVelocities(count);
    std::vector<CornerVectors> averageVelocities(count);
    std::vector<MotionWork> work(count);
    double seconds = original;
    double previous = 0;
    double previousResidual = 0;
    for (unsigned iteration = 0; iteration < 12; ++iteration) {
        // The midpoint load depends on the cut. Reusing the longer chord leaves a second, sometimes
        // unrepresentably short interval before impact. Freeze only the new mean velocity for this search.
        const auto half = displaceMatter(start, start.mesh.velocities, seconds * 0.5);
        if (!half) {
            if (!canShorten(half.error()) || cancellation.stop_requested()) {
                return std::unexpected(half.error());
            }
            break;
        }
        const auto middle = predictMiddle(start, revision, seconds, *half, material, cancellation);
        if (!middle) {
            if (!canShorten(middle.error()) || cancellation.stop_requested()) {
                return std::unexpected(middle.error());
            }
            break;
        }
        auto kick = pressureKick(start, *middle, seconds, finalVelocities, averageVelocities, work, cancellation);
        if (!kick) {
            if (!canShorten(kick.error()) || cancellation.stop_requested()) {
                return std::unexpected(std::move(kick.error()));
            }
            break;
        }
        auto result = safeDuration(start, contact, averageVelocities, seconds, sweptSeconds, cancellation);
        if (!result) {
            return std::unexpected(result.error());
        }
        if (!*result) {
            // With zero initial closing speed, a displacement fraction s corresponds to sqrt(s)
            // of the duration for constant acceleration. The linear cut can leave no hit at all.
            if (iteration == 0) {
                seconds = sweptSeconds * std::sqrt(contact.timeFraction);
                continue;
            }
            break;
        }
        const double residual = **result - seconds;
        if (residual == 0) {
            return request(seconds);
        }
        double next = **result;
        if (iteration == 0 && next > seconds) {
            // For zero initial approach speed the frozen-speed map is C / h. Its positive fixed
            // point is the geometric mean of the trial and the inferred time.
            next = std::sqrt(seconds) * std::sqrt(next);
        } else if (previous != 0 && (residual < 0) != (previousResidual < 0)) {
            // Interpolate the zero between opposite residuals. The full law retests every cut.
            next = std::lerp(seconds, previous, residual / (residual - previousResidual));
            if (next == seconds || next == previous) {
                return request(std::min(seconds, previous));
            }
        }
        previous = seconds;
        previousResidual = residual;
        seconds = next;
    }
    return request(0.5 * original);
}
} // namespace derivean::simulation::motion
