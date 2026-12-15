#include "planet-motion-event/fn/RefineContactTime.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/CanShorten.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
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

// The long frozen chord can resolve an early impact more accurately than a rounded short displacement.
// Use it only as a proposal when the remaining normal gap and moment arm already meet the contact bound.
// Otherwise bracket on the original trajectories. The actual trial still sweeps all owners.
bool resolvedEstimate(const MotionContact& contact, std::span<const CornerVectors> velocities, double seconds,
                      world::moving::CornerPaths paths, bool connected) {
    std::array<world::MaterialVolume, 2> initial{}, final{};
    for (std::size_t owner = 0; owner < 2; ++owner) {
        const auto point = owner == 0 ? contact.firstPoint : contact.secondPoint;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& path = paths[4 * owner + corner];
            final[owner].cornersMeters[corner] = path.back();
            path.front() = addVectors(path.front(), scaleVector(velocities[point][corner], seconds));
            initial[owner].cornersMeters[corner] = path.front();
        }
    }
    if (interiorsIntersect(initial[0], initial[1])) {
        return false;
    }
    auto hit = world::moving::sweptContact(paths, connected);
    if (!hit || !*hit) {
        return false;
    }
    const MotionContact local{(*hit)->timeFraction, 0, 1, world::roundExactPosition((*hit)->positionMeters),
                              (*hit)->unitNormalFromFirst};
    auto loads = contactLoads(initial, final, local, (*hit)->positionMeters, **hit);
    return loads && loads->has_value();
}

// Estimate early hits or find the first unsafe duration adjacent to a safe one.
// Only the proposed cut uses this local search. Acceptance rechecks the full moving mesh.
std::expected<std::optional<double>, MotionError> impactDuration(const MotionStage& start, const MotionContact& contact,
                                                                 std::span<const CornerVectors> velocities,
                                                                 double seconds, double sweptSeconds,
                                                                 std::stop_token cancellation) {
    const auto first = contact.firstPoint;
    const auto second = contact.secondPoint;
    const auto& original = start.matter->fields->extents;
    const bool connected = start.mesh.components[first] == start.mesh.components[second];
    double lower = 0;
    double upper = sweptSeconds;
    // At fixed coordinate spacing, doubling the chord gains a bit in the resolved displacement.
    const bool early = seconds < 0.5 * sweptSeconds;
    double probe = early ? sweptSeconds : seconds;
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
                upper = probe;
                bracketed = true;
                if (iteration == 0 && fraction > 0 && fraction < 0.5) {
                    const double candidate = probe * fraction;
                    if (!(candidate > 0)) {
                        return std::nullopt;
                    }
                    if (early && resolvedEstimate(contact, velocities, candidate, paths, connected)) {
                        return candidate;
                    }
                    probe = candidate;
                    continue;
                }
                if (iteration < estimateAttempts && fraction > 0) {
                    // Extrapolating just above half can send the next probe arbitrarily close to zero.
                    const double estimate = probe * (2 * fraction - 1);
                    if (estimate >= 0.5 * upper && estimate > lower && estimate < upper) {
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
        }
        // Nonnegative binary64 durations have the same order as their unsigned encodings.
        // Halve the count of representable times after the estimates. Even [0, max] takes at most 63 cuts.
        if (iteration < estimateAttempts) {
            probe = std::midpoint(lower, upper);
        } else {
            const auto middle = std::midpoint(std::bit_cast<std::uint64_t>(lower), std::bit_cast<std::uint64_t>(upper));
            probe = std::bit_cast<double>(middle);
        }
        if (probe == lower || probe == upper) {
            return upper;
        }
    }
    return std::nullopt;
}
} // namespace

std::unexpected<MotionError> refineContactTime(const MotionStage& start, std::uint64_t revision,
                                               const MotionContact& contact, double sweptSeconds,
                                               MaterialProvider material, std::stop_token cancellation) {
    if (!(contact.timeFraction > 0)) {
        // The acceleration constraint has already acted. There is no positive interval to bracket.
        return std::unexpected(MotionError{"unresolved initial contact after normal reaction", contact.firstPoint});
    }
    const auto timeLimit = [&] {
        return std::unexpected(
            MotionError{"positive contact estimate has no representable midpoint", contact.firstPoint});
    };
    const auto request = [&](double seconds) {
        const double cut = seconds > 0 && seconds < sweptSeconds ? seconds : sweptSeconds * 0.5;
        if (!(0.5 * cut > 0)) {
            return timeLimit();
        }
        return std::unexpected(MotionError{"motion reaches a new material contact", contact.firstPoint, 0, cut});
    };
    const auto count = start.mesh.nodes.size();
    std::vector<CornerVectors> finalVelocities(count);
    std::vector<CornerVectors> averageVelocities(count);
    std::vector<MotionWork> work(count);
    // A positive displacement fraction can underflow on the time scale of the probe.
    // The acceleration estimate only seeds the search. Every trial still requires its own sweep.
    const double original = sweptSeconds * contact.timeFraction;
    double seconds = 0.5 * original > 0 ? original : sweptSeconds * std::sqrt(contact.timeFraction);
    double previous = 0;
    double previousResidual = 0;
    for (unsigned iteration = 0; iteration < 12; ++iteration) {
        // The midpoint load depends on the cut. Reusing the longer chord leaves a second, sometimes
        // unrepresentably short interval before impact. Freeze only the new mean velocity for this search.
        const double midpointSeconds = seconds * 0.5;
        if (!(midpointSeconds > 0)) {
            return timeLimit();
        }
        const auto failure = [&](MotionError error) {
            if (canShorten(error) && !cancellation.stop_requested() && 0.5 * midpointSeconds > 0) {
                error.retrySeconds = midpointSeconds;
            } else {
                error.retrySeconds.reset();
            }
            return std::unexpected(std::move(error));
        };
        auto half = predictorVolumes(start, midpointSeconds, cancellation);
        if (!half) {
            return failure(std::move(half.error()));
        }
        // Later estimates can extend beyond the original incident time. Never evaluate forces
        // on a predictor that has already encountered another owner.
        auto earlier = firstMotionContact(start.matter, *half, start.mesh.components, cancellation);
        if (!earlier) {
            return failure(std::move(earlier.error()));
        }
        if (*earlier) {
            return failure(
                MotionError{"motion predictor reaches an earlier contact", (*earlier)->firstPoint, 0, {}, false, true});
        }
        auto middle = predictMiddle(start, revision, seconds, *half, material, cancellation);
        if (!middle) {
            return failure(std::move(middle.error()));
        }
        auto kick = pressureKick(start, *middle, seconds, finalVelocities, averageVelocities, work, cancellation);
        if (!kick) {
            return failure(std::move(kick.error()));
        }
        auto result = impactDuration(start, contact, averageVelocities, seconds, sweptSeconds, cancellation);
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
        if (iteration == 0 && (next > seconds || next < 0.5 * seconds)) {
            // From rest the frozen-speed map C / h has fixed point sqrt(C). Also use it when
            // acceleration more than doubles the closing speed relative to a linear predictor.
            next = std::sqrt(seconds) * std::sqrt(next);
        } else if (previous != 0 && (residual < 0) != (previousResidual < 0)) {
            // Interpolate the zero between opposite residuals. The full law retests every cut.
            next = std::lerp(seconds, previous, residual / (residual - previousResidual));
            if (next == seconds || next == previous) {
                return request(std::max(seconds, previous));
            }
        }
        previous = seconds;
        previousResidual = residual;
        seconds = next;
    }
    return request(0.5 * sweptSeconds);
}
} // namespace derivean::simulation::motion
