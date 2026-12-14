#include "planet-motion-event/fn/RefineContactTime.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::motion {
namespace {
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
            if (iteration < 4 && fraction > 0) {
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
                probe = upper;
                continue;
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
    for (unsigned iteration = 0; iteration < 12; ++iteration) {
        // The midpoint load depends on the cut. Reusing the longer chord leaves a second, sometimes
        // unrepresentably short interval before impact. Freeze only the new mean velocity for this search.
        const auto half = displaceMatter(start, start.mesh.velocities, seconds * 0.5);
        if (!half) {
            break;
        }
        const auto middle = predictMiddle(start, revision, *half, material, cancellation);
        if (!middle) {
            if (cancellation.stop_requested()) {
                return std::unexpected(middle.error());
            }
            break;
        }
        pressureKick(start, *middle ? **middle : start, seconds, finalVelocities, averageVelocities, work);
        auto result = safeDuration(start, contact, averageVelocities, seconds, sweptSeconds, cancellation);
        if (!result) {
            return std::unexpected(result.error());
        }
        if (!*result) {
            break;
        }
        const double next = **result;
        if (next == seconds || next == previous) {
            return request(std::min(next, seconds));
        }
        previous = seconds;
        seconds = next;
    }
    return request(0.5 * original);
}
} // namespace derivean::simulation::motion
